# QUARANTINE — 폐기된 가정·접근 (재사용 금지)

_최종 갱신: 2026-12-02. 현재 정본은 [resume.md](resume.md), [INTENTION.md](INTENTION.md)와 `src/unclassified_meta/`._

| 날짜 | 폐기된 것 | 이유 | 현재 근거 |
|---|---|---|---|
| 2026-11-19 | "OSD P257은 식물 한 그루" | 사용자 정정: 식물 3개체(P257/P262/P353) × 조건 × 3 반복 | INTENTION.md, `meta_*.tsv`의 plant 열 |
| 2026-11-19 | "centrifuger-quant EM이 리드 수에도 적용된다" | 소스(1.2.0-r371 Quantifier.hpp) 확인: EM은 abundance 열만, numReads는 균등 분할 | README "Reads that fit several taxa", fork `v1.2.0-pgl.1` `--em-reads` |
| 2026-11-19 | 고정 theta에서 뽑는 imputation | 모수 불확실성 누락(Codex r1) | em.imputations (Dirichlet tree / SIR 시작 체인) |
| 2026-11-19 | Gibbs 체인만 쓰는 imputation (prior 시작, 60·500 sweep) | 대규모 공유 리드에서 혼합이 매우 느려 사후분포보다 좁고 치우침(Codex r2–r4) | 위와 같음 |
| 2026-11-19 | Bayesian-bootstrap EM imputation | 희소 증거·겹치는 비식별 비율에서 오차(Codex r3) | 위와 같음 |
| 2026-11-19 | EM 정지 규칙: 전역 tol, per-target 상대 tol, Aitken count 외삽, 로그우도 증가 외삽 | 모두 MLE에서 먼 곳에서 거짓 수렴 가능(Codex r1–r8) | 인증된 tangent-plane gap (`em._dual_gap` / `em._gap`) |
| 2026-11-19 | SQUAREM 제안을 0으로 clip / 음수면 거부 | clip은 target 영구 제거, 거부는 느린 기어감 | 현재 값의 1e-3 바닥으로 projection |
| 2026-11-19 | dropped·unresolved 후보를 하나의 토큰으로 묶기 | 서로 무관한 생물이 분배에 영향(Codex r1) | 토큰에 taxID 유지 (`#dropped\|taxid`) |
| 2026-11-19 | panel_id 앞 12자 FASTA 태그 | 다른 패널 세대가 통과 가능(Codex r4) | 전체 panel_id 태그 |
| 2026-11-19 | "potexvirus-like 4개(CVX/PitVX/ZyVX/SchVX)는 서로 다른 바이러스" | 특징 간 염기 동일성 92–98 %, 샘플 간 상관 0.88–0.99 → 같은 종의 조각·변이체 | RNA/potex_check (Pronghorn OSD18), panel-taxonomy → Opuntia potexvirus A |
| 2026-11-19 | centrifuger 단일 입력 `-U` | 옵션은 `-u` | stageA.sbatch, README |
| 2026-11-20 | EM 기대값 0.5 리드 미만을 구조적 0 판정에서 "없음"으로 보기(구조적 0 문턱) | 사용자 요구: EM 값을 바꾸거나 임의 문턱을 두지 않는다 | ANCOM-BC2 규칙 그대로 + `detection` 근거표 (INTENTION.md) |
| 2026-11-20 | "imputation이 모두 같으면 MI는 완전데이터 t 검정을 재현한다"(df = ν_com) | 사용자 결정으로 Barnard–Rubin 공식을 FMI = 0에도 적용(ν_com(ν_com+1)/(ν_com+3)) | `em.rubin`, `4319f64`, tests/test_mi_pooling.py |
| 2026-11-20 | LCA의 구조적 0 = 그 조건에 생물이 없음 | T. cacti macho 기대 리드 0.35(검출 한계 안), CYVaV는 같은 umbra-like 무리가 P257 healthy에 있음 | docs/reports/osd18_structural_zero/REPORT.md |
| 2026-11-20 | OSD18 첫 배치의 `da_*_em/mi_results.tsv`(round-10 코드) | MI 결합 버그(p=1 fit 재검정) 이전 결과: RNA 종 q<0.05 242개 | `OSD18/<T>/repool_fix/`, v2 `da_*_em_sz/` |
| 2026-11-20 | OSD18 첫 배치 LCA 표(`taxa_*_lca`, `--panel-taxonomy` 없음)로 EM과 비교 | EM 표와 패널 collapse 조건이 달라 비교에 섞임 | `taxa_*_lca_ptx`, v2 결과 |
| 2026-11-20 | "새 EM 코드(main 속도 개선)는 이전 EM과 같은 표를 낸다" | OSD18에서 칸당 최대 1.65 리드 차이 관측. 원인은 정지 규칙(0.5 → 1e-4 nat)이며 새 표가 최대우도에 더 가깝다 | docs/reports/em_table_diff_20261123/REPORT.md |
| 2026-11-19 | "Validated by three independent statistical methods" 문구 | 세 방법은 같은 데이터·같은 조성 가정을 공유해 독립이 아님(사용자 명세) | "Robust across three complementary differential abundance frameworks", `docs/DESIGN_robustness.md` |
| 2026-11-20 | group term을 이름 접두어로 찾기 | group 이름으로 시작하는 다른 공변량의 term도 잡음 | `robustness.is_group_term`(model-matrix 열 이름 매칭, 7c6ae6d) |
| 2026-11-20 | alpha와 무관한 mde_80 | `--alpha`를 바꿔도 최소 검출 효과가 그대로 | `robustness.z_mde80(alpha)` (7c6ae6d) |
| 2026-11-25 | host genome 경로 `/data/gpfs/assoc/pgl/Eli/OSD/kraken2/input/Ococh_genome/Ococh_noHighGC.fa` | Eli가 `Eli/OSD/input/`으로 옮김(sha256 같음); robustness 잡 6328729–31·6328734–36이 이 때문에 실패 | `panel-build --host ococh=/data/gpfs/assoc/pgl/Eli/OSD/input/Ococh_noHighGC.fa` (`OSD18/rob_res.sbatch`) |
| 2026-11-30 | "Umbra-like virus가 OSD에서 증가한다" | P262·P353 macho에만 있고 P257에서는 healthy에 다른 변이체가 존재(반대 방향), 세 DA 방법 모두 미유의 | `OSD18/review_opus/`, `verify_v2.py` |
| 2026-11-30 | "OSD18 DNA에서 박테리아 36개 속이 macho에서 증가한다" | macho에서 host 대비 박테리아 read 총량이 약 9.3배 많아 CLR + pseudo-count가 비영 속 전체를 끌어올린 깊이·조성 착시(실제 비율 상승은 Actinomycetota 일부·Hymenobacter 등) | `OSD18/review_opus/`, `phyto_bact/10_rarefied/`, `share_check.tsv` (`02ea235`) |
| 2026-11-30 | "Phytoplasma가 OSD(macho)에서 감소한다" | DNA 30쌍·RNA 827 read 모두 ~25 bp 우연 일치 또는 host/미토콘드리아·엽록체 오매핑이며, 감소로 보인 것은 박테리아 총량(분모) 7–9배 차이에 따른 희석 착시 → 검출되지 않음 | `OSD18/phyto_bact/07_verify_summary/`, `review_opus/`, `osd18_caveats/REPORT.md` |
| 2026-11-30 | "OSD18 DNA의 *Paramecium* 297쌍(또는 Eli 3,601쌍) 검출" | hit 중앙값 27 bp이며 ≥60 bp·≥95 % id·≥90 % cov 일치가 masking 유무 모두 0/594(완화 기준도 2쌍뿐; 대조 서열 20/20 재현) → 속 동정 보류 | `docs/reports/osd18_caveats/followup_20261130/REPORT.md` §5 |
| 2026-11-30 | "`Opuntia viroid 2`가 SPAdes 300 bp cut-off 아래라 빠졌다" | RNA에 392-nt 완전 원형 contig(PP579661.1과 100 % 일치)로 조립되어 300 bp 기준 통과함; 단백질 기반 주석 + reference 부재가 누락 원인 | `OSD18/caveat_check/viroid/`, `followup_20261130/REPORT.md` §7 (`osd18_caveats/REPORT.md` L28 수정 대기) |
| 2026-11-30 | "14개 RNA `kreport` 미보고 clade를 0으로 채우기 / `caveat_check`의 'Viroids' 열 사용" | root+unclassified만 보고된 파일은 `NA` 처리가 맞고, `caveat_check`의 Viroids 열은 Riboviria taxid를 잘못 집계함 | `followup_20261130/scripts/rna_summary/s09_composition.py`, `caveat_check/viroid/read_counts.tsv` |
| 2026-11-30 | "반복(18 샘플) p-값을 독립 생물학적 표본 검정처럼 해석" | 실제 생물학적 단위는 식물 3개체(n=3)이므로 exact permutation 최소 양측 p = 0.25; 반복 단위 p는 기술 통계 | `docs/DESIGN_robustness.md` §3, `robustness.unit_level` (`02ea235`, `e067a27`) |
| 2026-11-30 | "Pilot KYZMNB rerun과 NL4CGS 원본 단순 합치기 / hostremoved 기준 중복 제거" | rerun(10/21/22)에 원본 read 39–54 %가 중복 포함돼 있고, hostremoved 기준 중복 제거 시 rerun 고유 read 차이 발생 → raw read 기준 중복 제거 후 병합(24는 rerun 단독) | `eli_pilot/{NL4CGS,KYZMNB}` |
| 2026-12-01 | "LOO에서 한 그룹이 전부 0이 되어 나온 NaN을 `not assessed`로 처리" | 한 단위가 한 그룹의 모든 비영 count를 독점해 fit이 깨진 경우는 `single_sample_driven`으로 보아야 함 | `robustness.zero_group_after_leaving_out`, `e067a27` |
| 2026-12-01 | "`bleed-floor` quantile 추정 시 0-count 기준 taxon 제외" | 잘 노출된 absent marker의 0을 빼면 오염률이 과대 추정됨 | `bleed.estimate`, `078556a` |
