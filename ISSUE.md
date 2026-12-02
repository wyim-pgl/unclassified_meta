# ISSUE — unclassified_meta

_최종 갱신: 2026-12-02. 작업 항목은 [TODO.md](TODO.md), 현재 상태는 [resume.md](resume.md)._

## Blocker
- 없음 (`integrate` `3da9578` 푸시는 아래 `REPORT.md` 28행 수정 커밋 및 사용자 승인 대기).

## In Progress / Awaiting Action
1. **로컬 `integrate` (`3da9578`) 푸시 및 `REPORT.md` 28행 수정 (TODO 1–2)**
   - `deff507`이 추가한 [docs/reports/osd18_caveats/REPORT.md](docs/reports/osd18_caveats/REPORT.md) 28행이 "SPAdes 300 bp 절단 기준 때문에 viroid 서열이 빠진다"는 식으로 남아 있음. 실제로는 *Opuntia viroid 2*(392 nt)가 기준을 통과했고 단백질 기반 주석 + panel reference 부재로 누락·오명명됨(후속 보고서 `followup_20261130/REPORT.md` 45행은 정상). 수정 시 `docs/reports/osd18_caveats/MANIFEST.json` sha256 정합성도 함께 확인 후 별도 커밋.
   - `integrate` 푸시 시 `12575df`·`078556a`·`e067a27`의 `Fixes #N`으로 GitHub 이슈 `#1`–`#9`가 자동 종료됨.
2. **Pronghorn `phyto_bact/10_rarefied` (Slurm `6334185`) 결과 수집 (TODO 3)**
   - 깊이 차이 보정 rarefied bacterial DA(43개 run) 결과 미수집 (`s10_collect.py` 실행/수집 필요).
3. **OSD18 robustness 및 bleed-floor 재실행 (TODO 4)**
   - 기존 `rob/da98_res`(`6331075–82`)는 unclassified read만 포함(Tobamovirus의 ~0.6%)하며 `5c0b3d9`..`e067a27` 반영 전 결과임.
   - Pronghorn `em_code`를 최신 `integrate`/`main`으로 동기화한 뒤 `da-robustness --taxa-table` + `bleed-floor`(`078556a` 출력 스키마 변경, `--absent-markers` 활용) + `detection --bleed-floor` 재실행 필요.

## To Go
- **GitHub `#10` — robustness / bleed-floor 저심각도 및 테스트 공백 (TODO 6)**:
  - `--bootstrap-fits` 경고 조건화는 `e067a27`로 반영 완료.
  - 남은 테스트 공백: `--taxa-table` + `--feature-subset`/`--rarefy-depth`, unpaired/mixed unit 설계 E2E, unequal-group `unit_exact_p_min`, Monte Carlo 분기, R vs Python group 정렬 E2E, 부분 untestable LOO, `bleed-floor`의 `no_rate`/min-markers/단일 lane/0-count absent markers/EM 소수 count, `--lca` 기반 bleed 폴더·누락 feature를 입력으로 받는 `detection --bleed-floor`.
- **`taxa-uncertainty` 부재 (`docs/DESIGN_robustness.md` §4, TODO 5)**:
  - `taxa-table`이 `equivalence_classes.tsv`를 저장하지 않고 `--merge-panel`이 `panel-quant` 폴더를 기록하지 않아 전체 테이블 pair-preserving read bootstrap이 없음. 현재 `--taxa-table`에서는 `abundance_stability = not_assessed`이며 어떤 feature도 `high_confidence`에 도달할 수 없음.
- **Eli caveat 잔여 파이프라인 기능 검토 (TODO 7)**:
  - `--host` 인간 T2T decoy 가이드/기본 지원 및 샘플별 사람 read 과다 경고 자동화(DNA S23, RNA 29/30).
  - 비암호화 RNA(viroid/satellite)용 nucleotide BLASTN + 원형성 판정, `< 1 kb` contig 종 명명 제한 규칙.
  - 관심 taxon(예: phytoplasma) 경쟁 참조 BLAST 재검증 단계.
- **2d. unclassified assembly 패널과 classified 배경의 중복·분할 점검 (TODO 9)**:
  - 확인된 것: `merged/reconciliation.tsv` 18 샘플 모두 ok(한 리드 이중 계수 없음), LCA 표 `--panel-taxonomy` 재병합(`taxa_{S,G}_lca_ptx`) 완료.
  - 남은 위험: EM 종 수준 collapse 40개(7.76 M 리드), above_rank 3개(41.3만 리드), no_taxid 39개(5.2만), dropped_lineage 12개(1.5만); 같은 생물이 배경 row와 패널 row로 나뉘는 경우(예: CYVaV) 목록화 및 대형 collapse contig 판정·chimera 확인.
- **3a. `da --imputations`가 fit을 순차 실행 (TODO 7)**: 종 수준 EM DA가 8.5–9시간(fit 10개 × 약 45분). fit 병렬화 검토.
- **3c. MI 결합 df가 매우 작음 (TODO 9)**: RNA 종 결합 특징 df 중앙값 1.04(DNA 속 5.58). `combine_imputations` 복원 완전데이터 df와 ANCOM-BC2 특징별 dof 비교 필요.
- **4. 코드 재검토 미완료 (TODO 9)**: round-11 수정분(링크 폴더 거부, `dropped_lineages`, `round_preserving`, 정수 추출)과 `5c0b3d9`..`e067a27` 전체 통합본의 Codex 재검토(round 12).

## Waiting
- **5. `integrate` → `origin/main` 푸시 승인** (및 `REPORT.md` L28 수정 커밋).
- **6. 시뮬레이션 `runs/` 23 GB 보존 여부** — 잡 임시폴더(`/home/wyim/.claude/jobs/d4415b8c/tmp/sim/runs`)에만 있음. 요약·스크립트·결과표는 `docs/reports/simulation_em_mi_20261119/`에 보존됨.
- **7. MaAsLin 3 추가 여부와 prevalence "있음" 기준** — 2026-11-20 제안, 사용자 답 없음. 상세 [INTENTION.md](INTENTION.md).
- **8. LOO `#3` 보수적 규칙 유지 여부** — `e067a27`에서 엄격한 쪽(`zero_group_after_leaving_out` → `single_sample_driven`)으로 구현; 반대 방향 원하면 변경 필요.
- **9. Pilot 데이터 병합·재시퀀싱 및 DB 구축 수치 확정 (TODO 8)** — NL4CGS 37–45 재시퀀싱 여부, 10·21·22 raw read 중복 제거 병합 착수, custom DB 통과 기준/decoy/3단계 reconciliation 결정.
- **10. 저장소 잡파일 정책** — `.ignore` 미추적 유지, `docs/reports/osd18_caveats/followup_20261130/tables/dna_all_genus_matched_counts.tsv.gz`(2.6 MB) 보관 여부.

## Resolved
- 2026-12-01: **GitHub 이슈 `#1`–`#9` 로컬 수정 및 `integrate` (`3da9578`) 병합** — `#1` `resolve_reference`, `#2` rarefaction 기준 그룹 고정·정수화, `#3` LOO 엄격 규칙·`loo_n_untestable`, `#4`/`#5` `bleed-floor` 0-marker 포함·`unique_counts`·Poisson 상한·lane별 기준·`unassessed`, `#6` fitted cohort 단위/share 점검·`unit_p_method`, `#7` `merged_unique_counts` 허용 오차·비중단·groupby 속도, `#8` `--feature-subset` manifest 검증, `#9` `detection` manifest digest 선캡처. 로컬 전체 테스트 457 passed(17분 51초, 이전 세션 기록).
- 2026-11-30: **파이프라인 4대 결함 수정 구현 (`5c0b3d9`, `0ae2764`, `02ea235`)** — `bleed-floor`, `da-robustness --taxa-table`, `--unit` 식물 단위 exact 검정·`share_check.tsv`·`--rarefy-depth`·`--feature-subset`.
- 2026-11-30: **OSD18 caveat·주장 심층 검증 및 `followup_20261130` (`deff507`, Opus, `caveat_check`, `phyto_bact`)** — Tobamovirus 감소 확정, Umbra-like 기각, Phytoplasma 미검출(분모 착시), DNA 36개 속 DA 철회(깊이/CLR 착시), *Opuntia viroid 2*(392-nt 원형) 발견, `s09_composition.py`로 RNA `kreport` 누락 0→`NA` 복구, S23(19.05%)·RNA 29/30 사람 오염 및 host 제외 영향 검증, *Aureobasidium* 지지 vs *Paramecium* 297쌍 보류, 합성 대조 검증.
- 2026-11-30: **Eli pilot NL4CGS / KYZMNB QC 완료** — NL4CGS 45 샘플(24·37–45 실패, 10·21 1/4 깊이) 및 KYZMNB 10/21/22 내 원본 read 39–54% 중복 확인.
- 2026-11-26: **OSD18 robustness 확장 1차 완료 (구 In Progress 1, 잡 `6331075–82`)** — host 경로 변경 수정(`--host ococh=...`) 후 완료 및 요약됨(RNA 5 high_confidence = *Opuntia potexvirus A*, DNA 4 high_confidence). 단, unclassified 전용 한계로 Phase 2 재실행 대상.
- 2026-11-24: **Centrifuger fork `plantgenomicslab/centrifuger` `v1.2.0-pgl.1` (`59b231f`, `f8f60e3`)** — Pronghorn 빌드, quant 테스트 17개·custom taxon 테스트 16개·doc check 통과, PR #114·lab wiki·website 문서 반영.
- 2026-11-26: **새 EM 표와 이전 EM 표 차이 원인 확인(구 3b)** — EM 정지 규칙(0.5 → 1e-4 nat), `docs/reports/em_table_diff_20261123/REPORT.md`, 잡 6328726.
- 2026-11-20–23: **OSD18 v2 실행·구조적 0 안전장치·Barnard–Rubin df(`4319f64`)·EM 속도 개선(`3a3c95e`)·BH 기본값(`06a4ecd`)·MI 결합 감사(`537f358`, `MI_POOLING_AUDIT.md`)·시뮬레이션(`simulation_em_mi_20261119`)·EM 수렴 개선** 모두 완료.
- 운영 메모: Slurm `scancel`은 잡 ID로 취소; `centrifuger` 단일 입력 옵션은 `-u`; DIAMOND 2.1.10 `blastx` 교착 시 해당 프로세스만 종료 후 재실행.
