---
license: other
license_name: polyform-noncommercial-1.0.0-no-claude
license_link: LICENSE
---

# `l1-lego` — Cache-Line Bounds and Exact Observations in Search, Dynamics, and Coding

[![License: PolyForm-NC-1.0.0 + No Claude](https://img.shields.io/badge/License-PolyForm--NC--1.0.0--NoClaude-red.svg)](LICENSE)

**Author:** David Tom Foss (`DT-Foss`)  
**Affiliation:** Wirkung Inc. (`wirku.ng`)  
**Contact / Commercial Licensing:** `david@wirku.ng`  
**License:** `PolyForm-Noncommercial-1.0.0` + **No Claude / Anthropic Exclusion** (`LicenseRef-PolyForm-NC-1.0.0-NoClaude`, see [`LICENSE`](LICENSE); EU DSM Directive 2019/790 Art. 4(3) TDM opt-out)  
**Monograph:** [`paper/L1-Lego.pdf`](paper/L1-Lego.pdf) (15 pages, 5 standalone TikZ vector figures)  
**Zenodo Preprint DOI (CERN):** [`10.5281/zenodo.25182453`](https://doi.org/10.5281/zenodo.25182453)  
**Zenodo Archive DOI (CERN):** [`10.5281/zenodo.25182455`](https://doi.org/10.5281/zenodo.25182455)

`l1-lego` provides a standalone C11 Zero-FP (`HW_FP === 0`, `BLAS === 0`) library uniting three cache-bounded executable species and their verified transformation morphisms: a six-cache-line `Matrix384` (`384 B`) Kronecker bitmatrix index (`LegoIndex`), a `32,512-byte` L1D-resident two-layer four-field state carrier with Kerr cavity delta-memory (`LegoCarrier`), and a lossless `QVECLEG1` multi-organ container with compositional stitching and circular 2-opt usage-attention placement.

---

## 1. Structural Obstructions

1. **L1D Capacity & Streaming Obstruction**: A `32 KiB` (`32,768 B`) level-one data cache holds `512` aligned `64-byte` lines. Dense streaming over `2,048` full `32 B` `MathSig128` records touches `1,024` cache lines (`2x` L1D capacity), and pointer-chasing trees or dense floating-point recurrent arrays spill across L1D and TLB boundaries. Partitioning search into `64`-pixel `Matrix384` tiles (`384 B = 6` cache lines) with six cumulative transmission plates and packing recurrent state into `LegoCarrier` (`32,512 B = 508` cache lines, `99.21875%` of `32,768 B`, `256 B` headroom) keeps each active phase resident inside L1D.
2. **Overflow-Free Hyperbolic Polarity & Circular Code Displacement**: Componentwise `LegoPair` multiplication and restoring Q1.30 Mobius addition (`l1_lego_mobius_add_q30`) preserve `[-Q30_MAX, +Q30_MAX]` without floating-point arithmetic, while circular 2-opt transposition (`lego_run_2opt_ua`) clusters co-occurring symbols inside the 4-bit `[-7, +7]` micro-delta window to lower placement energy strictly on every accepted swap.

---

## 2. Constructive Executable Species & Verified Morphisms

| Component | Header / Source | Measured Struct Sizes & Verified Invariants |
|---|---|---|
| **Species S1** (`Matrix384` + `LegoIndex`) | [`include/l1_lego.h`](include/l1_lego.h), [`src/matrix384.c`](src/matrix384.c) | `MathSig128` (`32 B`, `inv_q8 = 16 B`), `Matrix384` (`384 B`, 6 cache lines); `N=2048`, `Q=256`, `mats=15`, `pixels=950`, `hits=256`, `recall_q=100%`, `recall_cert=100%` (`fn=0/0`), `avg_reads=325.7/191.0`, `idx=620 us`, `q=71042 ns/q`; `lego_window` + `lego_cayley` (`p=998244353`). |
| **Species S2** (`LegoCarrier` + Kerr) | [`include/l1_lego.h`](include/l1_lego.h), [`src/carrier32k.c`](src/carrier32k.c) | `LegoLayer` (`16,256 B`), `LegoCarrier` (`32,512 B`, `99.21%` printed / `99.21875%` exact of `32 KiB` L1D, margin `256 B`); `1,024` steps, `kerr_writes=1024`, `nz_kerr_cells=5786`, `max_surp_q30=1073741823`, `kerr_thr=1048077717`, `fired=1`, `3395 ns/step`. |
| **Species S3** (`QVECLEG1` + 2-Opt) | [`include/l1_lego.h`](include/l1_lego.h), [`src/qvecleg1.c`](src/qvecleg1.c) | `L1LegoAtom` (`160 B`), `QvecLeg1Header` (`92 B`), `QvecLeg1OrganMeta` (`76 B`); `raw=158720 B -> archive=16313 B` (`dict=812 B`, `pay=15181 B`, `u_core=128 B`); `compose=256+256->480` (`dups=32`, `syn_and=0`); `2opt_stand: 89600->12800` (`sw=93`), `2opt_ua: 108040->47708`; `pruef_mdl=3985/39840 B`; `atom_diff=0`. |
| **Morphisms** ($\Phi_{1\to 2}, \Phi_{2\leftrightarrow 3}, \Phi_{1\to 3}$) | [`include/l1_lego.h`](include/l1_lego.h), [`src/morphisms.c`](src/morphisms.c) | $\Phi_{1\to 2}$: `steps=64`, `head_mismatch=0`, `pol_viol=0`, `kerr_writes=64`, `fired=1`, `cayley_pp=616218946`; $\Phi_{2\leftrightarrow 3}$: `atoms=128`, `raw=20480 B -> qvec=2309 B`, `2opt=7862->4620` (`sw=54`), `atom_diff=0`, `roundtrip_diff=0`; $\Phi_{1\to 3}$: `queries=64`, `organs=3`, `atoms=128`, `composed=64`, `retr_mismatch=0`, `atom_diff=0`, `archive=9641 B`. |

---

## 3. Quickstart: Zero-FP Build & Verification (`libc`)

Compiles cleanly with `gcc` under strict general-register integer flags (`-mno-sse -mno-avx`, x87/SSE/AVX suppressed) in [`Makefile`](Makefile) with zero floating-point instructions and zero BLAS imports:

```sh
make clean && make test && make verify
```

Verified receipts (`x86_64` Linux):

```text
[STRUCTS] sizeof(MathSig128)=32 B (inv_q8=16 B) | sizeof(Matrix384)=384 B
[STRUCTS] sizeof(LegoLayer)=16256 B | sizeof(LegoCarrier)=32512 B (L1D=32768 B, margin=256 B)
[STRUCTS] sizeof(L1LegoAtom)=160 B | sizeof(QvecLeg1Header)=92 B | sizeof(QvecLeg1OrganMeta)=76 B
[PASS S1] Matrix384(384 B, mats=15, pixels=950) | N=2048 Q=256 hits=256 | recall_q=100% recall_cert=100% (fn=0/0) | avg_reads=325.7/191.0 | idx=620 us | q=71042 ns/q
[PASS S2] LegoCarrier=32512 B (99.21% of 32KiB L1D) | steps=1024 kerr_writes=1024 nz_kerr_cells=5786 max_surp_q30=1073741823 kerr_thr=1048077717 fired=1 | 3395 ns/step
[PASS S3] QVECLEG1: raw=158720 B -> archive=16313 B (dict=812 B, pay=15181 B, u_core=128 B) | compose=256+256->480 (dups=32) | 2opt_stand: 89600->12800 (sw=93) | 2opt_ua: 108040->47708 | pruef_mdl=3985/39840 B | atom_diff=0
[PASS MORPH 1->2] steps=64 head_mismatch=0 pol_viol=0 kerr_writes=64 fired=1 cayley_pp=616218946
[PASS MORPH 2<->3] atoms=128 raw=20480 B -> qvec=2309 B | 2opt=7862->4620 (sw=54) | atom_diff=0 roundtrip_diff=0
[PASS MORPH 1->3] queries=64 organs=3 atoms=128 composed=64 | retr_mismatch=0 atom_diff=0 | archive=9641 B
=== ALL L1-LEGO TESTS PASSED ===
[ZERO-FP GATE] libl1lego.so: HW_FP=0 BLAS=0
[ZERO-FP GATE] tests/verify_l1_lego: HW_FP=0 BLAS=0
```

---

## 4. Citation & License

```bibtex
@misc{foss2026l1lego,
  author       = {Foss, David Tom},
  title        = {L1-Lego: Cache-Line Bounds and Exact Observations in Search, Dynamics, and Coding},
  year         = {2026},
  organization = {Wirkung Inc.},
  url          = {https://github.com/wirkung-research/l1-lego}
}
```

Licensed under **`PolyForm-Noncommercial-1.0.0`** + **No Claude / Anthropic Exclusion** (`LicenseRef-PolyForm-NC-1.0.0-NoClaude`, adapted from [`MITNC-1.0`](https://github.com/the-shop/mitnc); all rights reserved against Anthropic, PBC and its Affiliates, including EU DSM Directive 2019/790 Art. 4(3) TDM opt-out) — see [`LICENSE`](LICENSE). Commercial licensing and enterprise inquiries: **Wirkung Inc.** (`david@wirku.ng`).
