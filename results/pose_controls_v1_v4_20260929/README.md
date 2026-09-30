# Durable per-example physical wrong-pose feasibility audits

These are exact JSON bytes from the successful hosted feasibility workflows, copied before their temporary GitHub Actions artifacts expire. Each `rows` list records every train-derived complex and its match or failure. The common inner manifest SHA256 is `1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae`; the manifest can be regenerated from the frozen parent training split with `interface_esm.data.development`. No original validation or final-test record was evaluated.

| Version | Hosted run | Artifact ID | Matched inner train | Matched inner development | Audit SHA256 |
|---|---:|---:|---:|---:|---|
| V1 exact rigid matching | [36609071143](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36609071143) | 11052911413 | 0/228 | 0/64 | `cc7faa30e2539ab2142d96cd3141bd80bca11ec2ab21ad0ccbc5f4b25781f79f` |
| V2 loose rigid matching | [36610118998](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36610118998) | 11052982763 | 223/228 | 61/64 | `800082b6803847a67ed1a651e49f264df7ee35d9f865106f2f6212bb20dd5b92` |
| V3 interface receiver constraint | [36610666814](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36610666814) | 11052953789 | 25/228 | 11/64 | `0cd0008f5ecfb0e1217006d268786b0b4fbd6cdbe53985cb83b2a35105f52bc0` |
| V4 bounded tangential slide | [36611262549](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36611262549) | 11052374645 | 63/228 | 17/64 | `876188cf8a84a71d471905c5514ba50fc8f2c6efe308aa6ba99c017f0bf87289` |

The V2 rule's mean receiver-degree error averaged over all binder residues and concealed native-interface mismatch; therefore its high coverage did not qualify. V3 and V4 retained exact interface receiving masks and interface-degree bounds but failed the frozen 200 training / 50 development / 25 development-component feasibility threshold. No performance comparison between native and matched wrong physical poses was run. See `docs/FACTORIZED_EXPLORATORY_PROTOCOL.md` for exact proposals and amendments. The shared `development_audit.json` has SHA256 `971557f16fb9b1a0d313714ce6028818cfc5e32cd4dd1b29fac6f460299bca6c`.
