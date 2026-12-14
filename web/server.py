#!/usr/bin/env python3
"""Local web front end for the GenomeAlign Smith-Waterman engine.

Serves web/index.html and exposes POST /api/align, which shells out to the
compiled build/genome_align binary and relays its JSON output to the browser.

Usage:
    python3 web/server.py [--port 8000] [--binary build/genome_align]
"""

import argparse
import json
import subprocess
import sys
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

MAX_SEQUENCE_LENGTH = 20000
MAX_BODY_BYTES = 2 * (MAX_SEQUENCE_LENGTH + 1024)

WEB_DIR = Path(__file__).resolve().parent
REPO_ROOT = WEB_DIR.parent


class AlignHandler(BaseHTTPRequestHandler):
    server_version = "GenomeAlignWeb/1.0"
    binary_path = REPO_ROOT / "build" / "genome_align"

    def log_message(self, fmt, *args):  # quieter console
        sys.stderr.write("%s - %s\n" % (self.address_string(), fmt % args))

    # ---------- helpers ----------

    def _send(self, code, body, content_type):
        if isinstance(body, str):
            body = body.encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _send_json(self, code, payload):
        self._send(code, json.dumps(payload), "application/json; charset=utf-8")

    # ---------- routes ----------

    def do_GET(self):
        path = self.path.split("?", 1)[0]
        if path in ("/", "/index.html"):
            try:
                html = (WEB_DIR / "index.html").read_bytes()
            except OSError as error:
                self._send(500, "Cannot read index.html: %s" % error, "text/plain")
                return
            self._send(200, html, "text/html; charset=utf-8")
        elif path == "/api/health":
            self._send_json(200, {
                "ok": self.binary_path.exists(),
                "binary": str(self.binary_path),
            })
        else:
            self._send(404, "Not found", "text/plain; charset=utf-8")

    def do_POST(self):
        if self.path.split("?", 1)[0] != "/api/align":
            self._send(404, "Not found", "text/plain; charset=utf-8")
            return

        length = int(self.headers.get("Content-Length") or 0)
        if length <= 0 or length > MAX_BODY_BYTES:
            self._send_json(400, {"error": "Request body missing or too large."})
            return

        try:
            request = json.loads(self.rfile.read(length).decode("utf-8"))
        except (ValueError, UnicodeDecodeError):
            self._send_json(400, {"error": "Request body is not valid JSON."})
            return

        seq1 = str(request.get("seq1", "")).strip()
        seq2 = str(request.get("seq2", "")).strip()
        if not seq1 or not seq2:
            self._send_json(400, {"error": "Both sequences are required."})
            return
        if len(seq1) > MAX_SEQUENCE_LENGTH or len(seq2) > MAX_SEQUENCE_LENGTH:
            self._send_json(400, {
                "error": "Sequences are limited to %d bases each in the web UI."
                         % MAX_SEQUENCE_LENGTH
            })
            return

        args = [str(self.binary_path), "--seq1", seq1, "--seq2", seq2]
        for name in ("match", "mismatch", "gap"):
            if name in request and request[name] not in (None, ""):
                try:
                    args += ["--%s" % name, str(int(request[name]))]
                except (TypeError, ValueError):
                    self._send_json(400, {"error": "--%s must be an integer." % name})
                    return

        if not self.binary_path.exists():
            self._send_json(500, {
                "error": "Engine not built. Run `make` to create %s."
                         % self.binary_path
            })
            return

        try:
            completed = subprocess.run(
                args,
                capture_output=True,
                text=True,
                timeout=120,
                cwd=str(REPO_ROOT),
            )
        except subprocess.TimeoutExpired:
            self._send_json(504, {"error": "Alignment timed out after 120 s."})
            return
        except OSError as error:
            self._send_json(500, {"error": "Cannot run engine: %s" % error})
            return

        if completed.returncode != 0:
            message = (completed.stderr or "").strip().splitlines()
            self._send_json(400, {
                "error": message[0] if message else
                         "Engine exited with status %d." % completed.returncode
            })
            return

        try:
            result = json.loads(completed.stdout)
        except ValueError:
            self._send_json(500, {"error": "Engine produced unreadable output."})
            return

        self._send_json(200, result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=8000)
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--binary", default=str(REPO_ROOT / "build" / "genome_align"))
    options = parser.parse_args()

    AlignHandler.binary_path = Path(options.binary).resolve()
    if not AlignHandler.binary_path.exists():
        print("Warning: %s not found. Run `make` first." % AlignHandler.binary_path,
              file=sys.stderr)

    server = ThreadingHTTPServer((options.host, options.port), AlignHandler)
    print("GenomeAlign web UI -> http://%s:%d" % (options.host, options.port))
    print("Engine: %s" % AlignHandler.binary_path)
    print("Press Ctrl+C to stop.")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
