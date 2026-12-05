// lsdtt_http_fetch.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_http_fetch.hpp"

#include <cpl_conv.h>
#include <cpl_error.h>
#include <cpl_http.h>
#include <cpl_string.h>

#include "lsdtt_gdal_init.hpp"
#include "lsdtt_secret.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <cstring>

namespace lsdtt
{

bool http_fetch_available()
{
    gdal_init();
    return CPLHTTPEnabled() != 0;
}

bool http_request_body(const std::string& url, const std::string& post_body,
                       const lsdtt_http_request_options& o, std::string& body,
                       std::string& error)
{
    gdal_init();
    char** opts = nullptr;
    opts = CSLAddString(opts, ("TIMEOUT=" + std::to_string(o.timeout_seconds)).c_str());
    opts = CSLAddString(opts, ("MAX_RETRY=" + std::to_string(o.max_retry)).c_str());
    opts = CSLAddString(opts, "RETRY_DELAY=2");
    if (o.connect_timeout_seconds > 0)
        opts = CSLAddString(opts,
                            ("CONNECTTIMEOUT=" + std::to_string(o.connect_timeout_seconds)).c_str());
    if (!o.user_agent.empty())
        opts = CSLAddString(opts, ("USERAGENT=" + o.user_agent).c_str());
    if (!post_body.empty())
    {
        opts = CSLAddString(opts, ("POSTFIELDS=" + post_body).c_str());
        opts = CSLAddString(opts, "HEADERS=Content-Type: application/json");
    }

    CPLPushErrorHandler(CPLQuietErrorHandler);
    CPLHTTPResult* response = CPLHTTPFetch(url.c_str(), opts);
    CPLPopErrorHandler();
    CSLDestroy(opts);

    if (response == nullptr)
    {
        error = "no response from " + mask_url_query(url);
        return false;
    }
    if (response->nStatus != 0)
    {
        error = "request to " + mask_url_query(url) + " failed: " +
                (response->pszErrBuf ? response->pszErrBuf : "transport error");
        CPLHTTPDestroyResult(response);
        return false;
    }
    if (response->nDataLen <= 0 || response->pabyData == nullptr)
    {
        error = "empty response from " + mask_url_query(url);
        CPLHTTPDestroyResult(response);
        return false;
    }
    body.assign(reinterpret_cast<const char*>(response->pabyData),
                static_cast<std::size_t>(response->nDataLen));
    CPLHTTPDestroyResult(response);
    return true;
}

int http_status_from_gdal_result(int curl_status, const char* err_buf, bool has_content_range)
{
    if (err_buf != nullptr)
    {
        const char* marker = std::strstr(err_buf, "HTTP error code");
        if (marker != nullptr)
        {
            const char* p = marker + std::strlen("HTTP error code");
            while (*p == ' ' || *p == ':') ++p;
            const int code = std::atoi(p);
            if (code > 0) return code;
        }
    }
    if (curl_status != 0) return 0;
    return has_content_range ? 206 : 200;
}

namespace
{

struct probe_sink
{
    std::string data;
    std::size_t max_bytes = 0;
    bool        truncated = false;
};

// curl write callback: keep up to max_bytes, then stop the transfer (curl
// treats a short count as a write error, which ends the download).
size_t probe_write(void* buffer, size_t size, size_t count, void* arg)
{
    probe_sink* sink = static_cast<probe_sink*>(arg);
    const std::size_t n = size * count;
    const std::size_t room = sink->max_bytes > sink->data.size()
                           ? sink->max_bytes - sink->data.size() : 0;
    if (n > room)
    {
        sink->data.append(static_cast<const char*>(buffer), room);
        sink->truncated = true;
        return 0;
    }
    sink->data.append(static_cast<const char*>(buffer), n);
    return count;
}

} // namespace

lsdtt_http_probe_result http_probe(const std::string&                url,
                                   const lsdtt_http_request_options& o,
                                   std::int64_t                      range_bytes,
                                   std::size_t                       max_body_bytes)
{
    gdal_init();
    lsdtt_http_probe_result result;
    if (CPLHTTPEnabled() == 0)
    {
        result.transport_error = "this GDAL build cannot make HTTP requests";
        return result;
    }
    char** opts = nullptr;
    opts = CSLAddString(opts, ("TIMEOUT=" + std::to_string(o.timeout_seconds)).c_str());
    opts = CSLAddString(opts, ("MAX_RETRY=" + std::to_string(o.max_retry)).c_str());
    opts = CSLAddString(opts, "RETRY_DELAY=2");
    if (o.connect_timeout_seconds > 0)
        opts = CSLAddString(opts,
                            ("CONNECTTIMEOUT=" + std::to_string(o.connect_timeout_seconds)).c_str());
    if (!o.user_agent.empty())
        opts = CSLAddString(opts, ("USERAGENT=" + o.user_agent).c_str());
    if (range_bytes > 0)
        opts = CSLAddString(opts, ("HEADERS=Range: bytes=0-" +
                                   std::to_string(range_bytes - 1)).c_str());

    probe_sink sink;
    sink.max_bytes = std::max<std::size_t>(max_body_bytes, 1);
    CPLPushErrorHandler(CPLQuietErrorHandler);
    CPLHTTPResult* response = CPLHTTPFetchEx(url.c_str(), opts, nullptr, nullptr,
                                             probe_write, &sink);
    CPLPopErrorHandler();
    CSLDestroy(opts);

    result.body_head = sink.data;
    result.truncated = sink.truncated;
    if (response == nullptr)
    {
        result.transport_error = "no response from " + mask_url_query(url);
        return result;
    }
    bool has_content_range = false;
    for (char** h = response->papszHeaders; h != nullptr && *h != nullptr; ++h)
    {
        std::string header = *h;
        std::transform(header.begin(), header.end(), header.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        if (header.rfind("content-range", 0) == 0) has_content_range = true;
    }
    if (response->pszContentType != nullptr) result.content_type = response->pszContentType;

    // Stopping the transfer at max_body_bytes is our doing, not a transport
    // failure: a reply was coming in.
    const int curl_status = sink.truncated ? 0 : response->nStatus;
    result.http_status = http_status_from_gdal_result(curl_status, response->pszErrBuf,
                                                      has_content_range);
    result.transport_ok = result.http_status != 0;
    if (!result.transport_ok)
    {
        result.transport_error = "request to " + mask_url_query(url) + " failed: " +
            (response->pszErrBuf ? response->pszErrBuf : "transport error");
    }
    CPLHTTPDestroyResult(response);
    return result;
}

} // namespace lsdtt
