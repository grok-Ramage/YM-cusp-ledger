# How to verify this addendum seal
1. Check the files against the manifest. Repo lines are `<sha384>  <repo>@<branch>:<path>`: recompute `sha384sum <path>` in that branch. `box:` lines are files that exist only on the box (binary PNGs, and older worktree copies that are byte-identical to the named commit's blob).
2. Verify the ML-DSA-87 signature (OpenSSL ≥ 3.5):
   - `base64 -d FREEZE_ADDENDUM_MANIFEST_2026-12-08.sha384.mldsa87.sig.b64 > s.sig`
   - `openssl pkeyutl -verify -pubin -inkey freeze_mldsa87.pub.pem -rawin -in FREEZE_ADDENDUM_MANIFEST_2026-12-08.sha384 -sigfile s.sig` → "Signature Verified Successfully".
   - The public key is byte-identical to `freeze_2026-12-06/freeze_mldsa87.pub.pem`.
3. Verify the RFC 3161 tokens: see TSA_RECORD.md.
4. Parent seal: `freeze_2026-12-06/` (manifest SHA-384 `761ec6e7c2e7498baefb5f1a6fc3445ce806c5e1ae924fb54bfc4ac01b150ca290bc680f4ce16c083d2351708cecea46`), unchanged.

The addendum manifest's SHA-384 is `b97259279456380e81b4cf974a29c1dfd8068ffa62515abf13f1f9060a297f4daa7406e9bdd7438b3be5b3a7b2039adc`. The seal files in this folder (signature, tokens, TSA_RECORD.md, VERIFY.md, public key) are not listed in the manifest; they are the seal over it. FREEZE_2026-12-08_ADDENDUM.md (repo root) is listed.
