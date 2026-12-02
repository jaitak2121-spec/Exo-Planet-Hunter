# Phase 3 validation record

| Check | Recorded outcome |
| --- | --- |
| Offline test suite | 14 passed, 1 network test deselected |
| Live MAST-to-NASA archive integration | 1 passed, 14 offline tests deselected |
| Phase 2 preservation | All 67 listed local artifact hashes verified |
| Phase 3 acquisition | All 30 pinned FITS products verified, 58,795,200 bytes |
| Freeze and timing | Manifest, protocol and configuration matched their recorded hashes. Numerical catalogue snapshots followed completion of the blind searches. |
| Development gate | 16 complete paired injections across 2 development hosts. All 8 strong injections per method recovered. |
| Held-out integrity | 144 injections across 6 disjoint hosts, 576 completed searches, and no missing method records |
| Offline reproduction | Catalogue outcomes, scientific search rows, depth events, recovery bins and control threshold tables matched. Wall-clock timings varied by execution. |

The first supplemental archive request returned HTTP 403. A simpler query fetched the full set of published rows for the same targets, and the explicit time-system filter ran locally under the recorded selection rule. The initial default-row comparison remained archived. [Reproduction commands](../../QUICKSTART.md) · [PS alternate reference snapshot](supplemental/ps-alternatives.csv)
