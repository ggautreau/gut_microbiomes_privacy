#!/usr/bin/env python3
"""Queries the public similarity service of Faure et al. with the runs of local/nielsen_li_validation/forward/prep.json (forward_queries_prep.py): the 5,000 nearest runs of each, one request at a time, 1 s apart.

    python3 -I forward_queries_query.py          # network, from the root of the package; appends to local/nielsen_li_validation/forward/answers.jsonl, one line per query (run, study, subject, sample, results); a query already answered is not sent again

The request is that of the queries of the donors (run accession, sync, topk 5000) and holds nothing else. The certificate of the host expired on 26 November 2026 (checked with openssl on
1 December 2026: chain valid up to the system roots, host name valid, only the date of the leaf is past). The client verifies the certificate as usual first. While the certificate is expired,
it accepts that one certificate only, by its SHA-256 fingerprint; when the host renews it, the fingerprint is no longer the same and the usual verification applies again.
"""
import hashlib, http.client, json, os, ssl, time, urllib.error, urllib.request

HERE = "local/nielsen_li_validation/forward"
URL = "https://similarity.logan-search.org/search"
PIN = "16984237c8f806ea07c52566637b73b47ace6946cbfd7bdc4c5c7d82a1809ccb"      # sha256 of the DER certificate that expired on 26 November 2026
_CTX = ssl.create_default_context(); _CTX.check_hostname = False; _CTX.verify_mode = ssl.CERT_NONE
used_pin = [False]


class _Pinned(http.client.HTTPSConnection):
    def connect(self):
        super().connect()
        if hashlib.sha256(self.sock.getpeercert(binary_form=True)).hexdigest() != PIN:
            self.close(); raise ssl.SSLError("certificate differs from the pinned one")


class _PinHandler(urllib.request.HTTPSHandler):
    def https_open(self, req):
        return self.do_open(_Pinned, req, context=_CTX)


_opener = urllib.request.build_opener(_PinHandler)


def post(run, topk=5000, timeout=600):
    body = json.dumps({"sample_id": run, "sync": True, "topk": topk}).encode()
    mk = lambda: urllib.request.Request(URL, body, {"Content-Type": "application/json"})
    if not used_pin[0]:
        try:
            return json.load(urllib.request.urlopen(mk(), timeout=timeout))
        except urllib.error.URLError as e:
            if not (isinstance(e.reason, ssl.SSLCertVerificationError) and "expired" in str(e.reason)):
                raise
            used_pin[0] = True
    try:
        return json.load(_opener.open(mk(), timeout=timeout))
    except (ssl.SSLError, urllib.error.URLError) as e:
        if "pinned" not in str(e):
            raise
        used_pin[0] = False                       # the certificate changed: back to the usual verification
        return json.load(urllib.request.urlopen(mk(), timeout=timeout))


Q = json.load(open(f"{HERE}/prep.json"))["q"]
out = f"{HERE}/answers.jsonl"
done = {json.loads(l)["run"] for l in open(out) if "results" in json.loads(l)} if os.path.exists(out) else set()
fails = sent = 0
with open(out, "a") as fh:
    for q in Q:
        if q["run"] in done:
            continue
        d, err = None, ""
        for att in range(3):
            try:
                d = post(q["run"]); break
            except Exception as e:
                err = str(e); time.sleep(5 * (att + 1))
        rec = {"run": q["run"], "study": "NielsenHB_2014", "subject": q["subject"], "sample": q["sample"]}
        if d and d.get("status") == "completed":
            rec["results"] = {k: round(v["score"], 5) for k, v in d["results"].items()}
        else:
            fails += 1; rec["error"] = (d or {}).get("error") or err
        fh.write(json.dumps(rec) + "\n"); fh.flush()
        sent += 1; time.sleep(1)
print(f"finished; {sent} sent, {fails} failed, {len(Q) - sent} already answered; pinned certificate used: {used_pin[0]}")
