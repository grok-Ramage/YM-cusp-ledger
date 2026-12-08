# RFC 3161 timestamps: freeze addendum 2026-12-08
- Manifest: `FREEZE_ADDENDUM_MANIFEST_2026-12-08.sha384`, SHA-384 = `b97259279456380e81b4cf974a29c1dfd8068ffa62515abf13f1f9060a297f4daa7406e9bdd7438b3be5b3a7b2039adc`.
- Query (`manifest.tsq.b64`): SHA-384 message imprint, nonce 0x6C7782BCEABCF978, certificate requested.
- Requested 2026-12-08 18:39:14 EST (box clock), zero cost. Both requests returned HTTP 200, status Granted.

| TSA | endpoint | token time (genTime, UTC) | = EST | signer chain | verification |
|---|---|---|---|---|---|
| Sectigo | https://timestamp.sectigo.com | 2026-12-08 23:39:15 GMT | 2026-12-08 18:39:15 EST | Sectigo Public Time Stamping Signer R37 → CA R41 → Root R46 | `openssl ts -verify` against the system CA bundle: OK (with -data and with -queryfile) |
| DigiCert (relayed by rfc3161.ai.moda) | https://rfc3161.ai.moda | 2026-12-08 23:39:15 GMT | 2026-12-08 18:39:15 EST | DigiCert SHA384 RSA4096 Timestamp Responder 2026 1 → DigiCert Trusted G4 TimeStamping RSA4096 SHA256 2025 CA1 → DigiCert Trusted Root G4 | OK (with -data and with -queryfile) |

- freetsa.org was not tried this time (it failed 3 times on 2026-12-06).

## Verify
- `base64 -d sectigo.tsr.b64 > sectigo.tsr`
- `openssl ts -verify -data FREEZE_ADDENDUM_MANIFEST_2026-12-08.sha384 -in sectigo.tsr -CAfile <system CA bundle>`
