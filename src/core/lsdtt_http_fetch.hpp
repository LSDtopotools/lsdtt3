// lsdtt_http_fetch.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Small HTTP requests through GDAL's CPLHTTPFetch (the only HTTP client lsdtt3
// uses), shared by the raster and lithology fetchers. Errors report the URL with
// its query masked, because some services put credentials there.
// GDAL-free header.
// -----------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <cstdint>
#include <string>

namespace lsdtt
{

struct lsdtt_http_request_options
{
    int timeout_seconds = 60;          // whole request
    int connect_timeout_seconds = 0;   // 0 = GDAL's default
    int max_retry = 3;                 // transient failures, 2 s apart
    std::string user_agent;            // empty = GDAL's default
};

// True if GDAL was built with curl, so HTTP requests can be made at all.
bool http_fetch_available();

// GET (post_body empty) or POST (JSON body) `url`; the response body goes to
// `body`. Returns false with `error` set on a transport failure or an empty
// response. Never throws.
bool http_request_body(const std::string& url, const std::string& post_body,
                       const lsdtt_http_request_options& opts, std::string& body,
                       std::string& error);

// -----------------------------------------------------------------------------
// http_probe
//
// One small GET that keeps what http_request_body throws away: the HTTP status
// and whether the failure was in transport (DNS, connect, TLS, timeout) or an
// HTTP error reply. Used to decide whether a download link still works (a
// stale link is an HTTP error or a wrong body from a reachable host; being
// offline is a transport failure everywhere).
//
// range_bytes > 0 sends "Range: bytes=0-(range_bytes-1)", so a probe of a large
// file fetches only its head. At most max_body_bytes of the body are kept; a
// longer body is cut off there (truncated = true) and the transfer stopped, so
// a probe never downloads a whole file even from a server that ignores Range.
//
// GDAL's CPLHTTPResult reports curl's error code in nStatus (0 for any HTTP
// reply, including 404) and an HTTP error only as the text
// "HTTP error code : <n>" in pszErrBuf; http_status_from_gdal_result decodes
// that. Never throws.
// -----------------------------------------------------------------------------
struct lsdtt_http_probe_result
{
    bool        transport_ok = false;   // a reply came back (any HTTP status)
    int         http_status  = 0;       // 200, 206, 404, 503, ...; 0 without a reply
    std::string transport_error;        // curl's message when !transport_ok
    std::string content_type;
    std::string body_head;              // the first max_body_bytes of the body
    bool        truncated = false;      // body cut at max_body_bytes
};

lsdtt_http_probe_result http_probe(const std::string&                url,
                                   const lsdtt_http_request_options& opts,
                                   std::int64_t                      range_bytes = 0,
                                   std::size_t                       max_body_bytes = 65536);

// The HTTP status of a GDAL HTTP result: the code in "HTTP error code : <n>"
// when err_buf carries one, else 206 if the reply had a Content-Range header
// and 200 otherwise. 0 when curl_status != 0 and err_buf has no HTTP code (a
// transport failure). Pure; exposed for the offline tests.
int http_status_from_gdal_result(int curl_status, const char* err_buf, bool has_content_range);

} // namespace lsdtt
