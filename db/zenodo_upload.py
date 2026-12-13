"""Upload a release folder (db/release.py) as a new version of the SACred Zenodo record.

    export ZENODO_TOKEN=...                                         # personal token, scopes deposit:write (+ deposit:actions to publish)
    python db/zenodo_upload.py data/zenodo/sac-sites-v0.5           # dry run: what would happen
    python db/zenodo_upload.py data/zenodo/sac-sites-v0.5 --go      # draft of the new version, files replaced, metadata updated
    python db/zenodo_upload.py data/zenodo/sac-sites-v0.5 --go --publish   # also publish (cannot be undone)
    add --sandbox to try it on sandbox.zenodo.org (needs a sandbox token and a record there: --record <id>)

Without --publish the new version stays a draft: check it on zenodo.org (Upload -> the draft) and publish there.
Creators, title, licence and keywords are kept from the previous version; version, publication date and a
"what is new" paragraph (from CHANGELOG.md) are set. Files are uploaded flat, as in v0.4. Every upload is checked
against the local MD5. The token is read from the environment only and never printed.
"""
import argparse
import hashlib
import html
import json
import os
import re
import sys
import time
from urllib.parse import quote
from datetime import date

import socket

import requests
import urllib3.util.connection

# IPv4 only: over IPv6 the connection to zenodo.org hung in SYN-SENT (2026-12-13)
urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET

class ApiError(Exception):
    pass


RECORD = "23580900"          # SACred v0.4 (concept DOI 10.5281/zenodo.23580899)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def whats_new(folder, version):
    """The CHANGELOG section of this version as an HTML paragraph and list."""
    text = open(os.path.join(folder, "CHANGELOG.md")).read()
    m = re.search(r"^## %s .*?\n(.*?)(?=^## |\Z)" % re.escape(version), text, re.S | re.M)
    items = [l[2:].strip() for l in (m.group(1) if m else "").splitlines() if l.startswith("- ")]
    items = [re.sub(r"`([^`]*)`", r"<code>\1</code>", html.escape(i, quote=False)) for i in items]
    return "<p><strong>Version %s (%s):</strong></p><ul>%s</ul>" % (
        version, date.today().strftime("%B %Y"), "".join("<li>%s</li>" % i for i in items))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("--go", action="store_true", help="create the draft and upload (default: dry run)")
    ap.add_argument("--publish", action="store_true", help="publish the new version after the upload")
    ap.add_argument("--sandbox", action="store_true")
    ap.add_argument("--record", default=RECORD)
    ap.add_argument("--draft", help="id of the open new-version draft (default: found among your drafts)")
    a = ap.parse_args()

    files = sorted(os.path.join(dp, f) for dp, _, fs in os.walk(a.folder) for f in fs)
    names = [os.path.basename(f) for f in files]
    if len(set(names)) != len(names):
        sys.exit("two files share a name; the flat upload would overwrite one")
    meta_local = json.load(open(os.path.join(a.folder, "zenodo_metadata.json")))["metadata"]
    version = meta_local["version"]
    total = sum(os.path.getsize(f) for f in files)
    print("%d files, %.0f MB, version %s -> new version of record %s%s" % (
        len(files), total / 1e6, version, a.record, " (sandbox)" if a.sandbox else ""))
    if not a.go:
        print("dry run; add --go to upload")
        return

    token = os.environ.get("ZENODO_TOKEN")
    if not token:
        sys.exit("set ZENODO_TOKEN in the environment")
    api = "https://%szenodo.org/api" % ("sandbox." if a.sandbox else "")
    s = requests.Session()
    s.headers["Authorization"] = "Bearer " + token

    def call(method, url, ok=(), **kw):
        """One API call; server errors (5xx) are retried 3 times. Status codes in ok are returned, not fatal."""
        timeout = kw.pop("timeout", 600)
        for attempt in range(4):
            if hasattr(kw.get("data"), "seek"):
                kw["data"].seek(0)
            r = s.request(method, url, timeout=timeout, **kw)
            if r.status_code < 500 or attempt == 3 or method == "POST":   # POST is not repeated
                break
            print("    %s -> %d, retry in %d s" % (method, r.status_code, 10 * (attempt + 1)))
            time.sleep(10 * (attempt + 1))
        if r.status_code >= 400 and r.status_code not in ok:
            raise ApiError("%s %s -> %d: %s" % (method, url.replace(api, ""), r.status_code, r.text[:300]))
        return r.json() if r.content and r.headers.get("Content-Type", "").startswith("application/json") else {}

    # the open new-version draft: --draft, else a draft of yours in the same concept, else a new one
    latest = call("GET", "%s/records/%s" % (api, a.record))
    concept = str(latest.get("conceptrecid") or latest.get("parent", {}).get("id", ""))
    draft_id = a.draft
    if not draft_id:
        mine = call("GET", "%s/deposit/depositions" % api, params={"status": "draft", "size": 100})
        found = [d for d in (mine if isinstance(mine, list) else []) if str(d.get("conceptrecid")) == concept]
        draft_id = str(found[0]["id"]) if found else None
    if draft_id:
        draft_url = "%s/deposit/depositions/%s" % (api, draft_id)
    else:
        latest_id = str(call("GET", latest["links"]["latest"])["id"]) if latest.get("links", {}).get("latest") else a.record
        draft_url = call("POST", "%s/deposit/depositions/%s/actions/newversion" % (api, latest_id))["links"]["latest_draft"]
    draft = call("GET", draft_url)
    print("draft %s (concept %s)" % (draft["id"], concept), flush=True)

    # files through the records API (the old deposit API answers 500 on deletes in new-version drafts, 2026-12-13);
    # a file already in the draft with the same name and MD5 is kept, so a rerun continues where it stopped
    files_url = "%s/records/%s/draft/files" % (api, draft["id"])
    local = {n: (p, md5(p)) for p, n in zip(files, names)}
    remote = {e["key"]: e.get("checksum", "").split(":")[-1] for e in call("GET", files_url).get("entries", [])}
    keep = {k for k, c in remote.items() if k in local and c == local[k][1]}
    for k in sorted(set(remote) - keep):
        call("DELETE", "%s/%s" % (files_url, quote(k)), ok=(404,))
    print("draft files: %d kept, %d removed, %d to upload" % (len(keep), len(set(remote) - keep), len(local) - len(keep)))

    todo = [n for n in names if n not in keep]
    for k, name in enumerate(todo, 1):
        path, digest = local[name]
        for attempt in range(4):              # Zenodo answers 500 now and then: drop the half-done entry, try again
            try:
                call("DELETE", "%s/%s" % (files_url, quote(name)), ok=(404,))
                call("POST", files_url, json=[{"key": name}])
                with open(path, "rb") as fh:
                    call("PUT", "%s/%s/content" % (files_url, quote(name)), data=fh, timeout=3600,
                         headers={"Content-Type": "application/octet-stream"})
                r = call("POST", "%s/%s/commit" % (files_url, quote(name)))
                if r.get("checksum", "").split(":")[-1] != digest:
                    raise ApiError("checksum mismatch for %s" % name)
                break
            except (ApiError, requests.RequestException) as e:
                if attempt == 3:
                    raise
                print("    %s: %s; retry in %d s" % (name, str(e)[:120], 20 * (attempt + 1)), flush=True)
                time.sleep(20 * (attempt + 1))
        print("  [%d/%d] %s %.1f MB ok" % (k, len(todo), name, os.path.getsize(path) / 1e6), flush=True)

    meta = dict(draft["metadata"])                           # creators, title, licence, keywords as before
    for key in ("doi", "prereserve_doi"):
        meta.pop(key, None)
    meta["version"] = version
    meta["publication_date"] = date.today().isoformat()
    old = re.sub(r"<p><strong>Version [^<]*</strong></p><ul>.*?</ul>", "", meta.get("description", ""), flags=re.S)
    meta["description"] = whats_new(a.folder, version) + old
    call("PUT", draft_url, data=json.dumps({"metadata": meta}), headers={"Content-Type": "application/json"})
    print("metadata updated (version %s, %s)" % (version, meta["publication_date"]))

    if a.publish:
        r = call("POST", "%s/actions/publish" % draft_url)
        print("published: https://doi.org/%s" % r.get("doi", "?"))
    else:
        print("draft ready, not published: %s" % draft["links"].get("html", draft_url))


if __name__ == "__main__":
    try:
        main()
    except ApiError as e:
        sys.exit("%s\nrerun the same command to continue (finished files are kept)" % e)
