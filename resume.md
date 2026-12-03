# resume — 현재 상태 (2026-12-03 기준)

관련 기록: [INTENTION.md](INTENTION.md) · [TODO.md](TODO.md) · [ISSUE.md](ISSUE.md) · [QUARANTINE.md](QUARANTINE.md) · [AGENTS.md](AGENTS.md) · [README.md](README.md) · [DESIGN_robustness.md](docs/DESIGN_robustness.md)

## 위치와 git (2026-12-03)
- 현재 통합 작업 worktree: `/mnt/f/scratch/develop/unclassified_meta/.claude/worktrees/additional`, 브랜치 `integrate` (커밋 후 `origin/main` 및 `origin/em-imputation`에 반영).
- `8b88a0f` (2026-12-02): `INTENTION.md`, `ISSUE.md`, `QUARANTINE.md`, `TODO.md`, `resume.md` 계획·백로그 문서 정리 커밋.
- 이후 커밋·반영 구현: `REPORT.md` L28/MANIFEST 수정, `taxa-uncertainty`(`taxa_uncertainty.py`, `taxa.py`, `robustness.py`, `cli.py`), `--viroid` + 원형성/단편/`protein_only` + `contamination_qc.tsv`/`hit_evidence.tsv` (`config.py`, `classify.py`, `panel.py`, `extract.py`, `taxa.py`, `manifest.py`), `da --imputations` 병렬화 (`da.py`), `#10` 보강·신규 테스트 (`tests/test_taxa_uncertainty.py`, `tests/test_diagnostics.py`, `test_robustness.py`, `test_bleed.py`), `docs/DESIGN_robustness.md`, `README.md` 업데이트.
- 이전 푸시 기준점: `9e3e92f` (2026-11-30, `a9de293` LOO `not assessed` 수정 + `430842d` 병합).
- 메인 checkout `/mnt/f/scratch/develop/unclassified_meta`(`main`) 및 worktree `unclassified_meta-p257fix`(`em-imputation`)는 `origin/main`·`origin/em-imputation`과 동기화 대상.
- `integrate`에 포함·반영된 커밋(`9e3e92f..`):
  - `deff507` (2026-11-30): OSD18 caveats 후속 검증 분석·보고서 (`docs/reports/osd18_caveats/`, 129개 파일; 후속 커밋에서 `REPORT.md` L28 교정 완료).
  - `4f65ab0` (2026-11-30): `origin/main`(`9e3e92f`) 병합.
  - `5c0b3d9` (2026-11-30): `bleed-floor` 신규 명령 및 `detection --bleed-floor` 추가 (`src/unclassified_meta/bleed.py`, `detection.py`, `cli.py`).
  - `0ae2764` (2026-11-30): `da-robustness --taxa-table` (분류된 read + 패널 통합 테이블 대상) 및 `taxa-table --merge-panel`의 `unique_counts.tsv` 출력 추가.
  - `02ea235` (2026-11-30): `da-robustness` 단위 수준(`--unit`) exact permutation/sign-flip·descriptive t(`unit_level.tsv`), `share_check.tsv` / `sample_shares.tsv`, `--feature-subset`, `--rarefy-depth` / `--rarefy-seeds` 추가.
  - `4da7723`, `ed9eb0b` (2026-11-30): 위 기능 브랜치들 통합 병합.
  - `12575df` (2026-11-30): GitHub `#7` 수정 (`merged_unique_counts` 행별 허용 오차 확장·불일치 시 경고 후 생략·groupby 속도 개선).
  - `078556a` (2026-11-30, merge `744be58`): GitHub `#4`, `#5`, `#9` 수정 (`bleed-floor` 0-marker 포함·`unique_counts` 우선·Poisson 상한·lane별 기준·`unassessed`·`detection` manifest digest 선캡처).
  - `e067a27` (2026-11-30, merge `3da9578`): GitHub `#1`, `#2`, `#3`, `#6`, `#8`, `#10` 일부 수정 (`resolve_reference`, rarefaction 기준 그룹 고정·정수화, LOO `zero_group_after_leaving_out` 보수적 규칙, fitted cohort 단위/share 점검, subset manifest 검증, `--bootstrap-fits` 경고 조건화).
- GitHub 이슈(`wyim-pgl/unclassified_meta`): `#1`–`#9`(`12575df`·`078556a`·`e067a27`) 및 `#10`(후속 보강 테스트·구현 커밋 `Fixes #10`) 모두 푸시 시 자동 종료 대상.

## 검증
- 로컬 전체 테스트(모든 `src/`·`tests/` 수정 완료 후 실행, 2026-12-02): **474 passed**, 0 failed, 0 skipped, 37분 00초 (`2220.14s`, `AGENTS.md` 명령). 이후 `TODO.md`/`ISSUE.md`/`resume.md`만 최종 갱신함.
- [docs/reports/osd18_caveats/MANIFEST.json](docs/reports/osd18_caveats/MANIFEST.json) 내 `REPORT.md` sha256(`1ce49c75c222badeeb32732ddf9a6dffcf7ba1bff648709dac7c79a73d657f11`) 일치 검증 완료.
- 직전 통합(`3da9578`): 457 passed(17분 51초, 이전 세션 기록).
- 이전 마일스톤: `ed9eb0b` 404 passed; `9e3e92f`(`a9de293`) 377 passed; `734c77e` + RNA 요약 회귀 4개 379 passed; `7c6ae6d` 366 passed; `ace3467` 375 passed.
- Centrifuger lab fork `plantgenomicslab/centrifuger` (`v1.2.0-pgl.1` = `59b231f`, README/웹/위키/PR #114 그림 반영 `f8f60e3`): Pronghorn 빌드 및 quant 테스트 17개·custom taxon 테스트 16개·doc check 통과(이전 세션 기록 Slurm `6330955`, `6330956`).

## 실데이터 OSD18 현황 (Pronghorn `/data/gpfs/assoc/pgl/develop/unclassified_meta_test/OSD18/`)
- **v2 기본 실행 (완료, 2026-11-20, 코드 `em_code_v2/`=`ace3467`)**: RNA/DNA 종·속 EM DA, `taxa_{S,G}_lca_ptx`, `detection_{S,G}`, `da_{S,G}_{lca,em}_sz` 완료(`docs/reports/osd18_structural_zero/REPORT.md`).
- **Robustness 확장 1차 (완료, 2026-11-25, 잡 `6331075–82`, 코드 `em_code_v3/`=`734c77e`)**: `rob/resolutions`, `rob/da98_res`. RNA 197 feature 중 5 `high_confidence`(전부 potexvirus-like = *Opuntia potexvirus A*), 97 `exploratory`; DNA 268 feature 중 4 `high_confidence`(phage 3 + Yasminevirus-like). 단, unclassified read만 다뤄(Tobamovirus의 ~0.6%) 수정된 `integrate` 코드로 `--taxa-table`·`--bleed-floor` 재실행이 필요함.
- **OSD18 caveat·주장 심층 재검증 (완료, 2026-11-30, `deff507` + `review_opus/` + `caveat_check/` + `phyto_bact/`)**:
  - **Tobamovirus (*Rattail cactus necrosis-associated virus*)**: 3개 식물 모두에서 macho가 최소 370배~4,600배 낮음(이전 세션 기록 기준 plant-level paired t p≈0.003–0.011); P257/P353 macho의 극소량은 교차 오염 가능성.
  - **Umbra-like (CYVaV 등)**: P262·P353은 macho↑이나 P257은 healthy에 다른 변이체 존재(반대 방향), 세 방법 모두 미유의 → "OSD에서 증가" 지지 안 됨.
  - **Phytoplasma**: DNA 30쌍·RNA 827 read 모두 ~25 bp 우연 hit 또는 host/미토콘드리아·엽록체 오매핑 → **검출되지 않음** (Eli의 macho↓는 박테리아 총량 7–9배 차이에 따른 분모 착시).
  - **DNA 박테리아**: macho에서 총량 ~7–9배 증가(*Pseudomonas oryzihabitans* 우세) 및 다양성 감소. 기존 36개 속 DA는 깊이/CLR 착시로 철회; 비율 상승 후보는 *Actinomycetota* 일부·*Hymenobacter* 등. rarefied DA(`phyto_bact/10_rarefied/`, 잡 `6334185`) 결과 수집 대기.
  - **Opuntia viroid 2 (PP579661.1)**: RNA 392-nt 완전 원형 contig(100% 일치; P257 H/M, P262 M; DNA 0). 300 bp cut-off는 통과했으나 단백질 기반 주석 + reference 부재로 누락·오명명됨(`docs/reports/osd18_caveats/REPORT.md` L28 교정 반영).
  - **Host QC 및 매칭 필터 (`followup_20261130/`, `deff507`)**: RNA 14/18 `kreport` 누락 0→`NA` 복구(`s09_composition.py`). DNA S23은 엄격 사람 단독 지지 19.05%(177,692/932,937쌍), RNA macho 29(16.3%)·30(52.8%)도 사람 오염; 사람·식물 host 제외 전후 DNA 세균 유의 속 목록 동일. *Aureobasidium* 70.6%(32,631/46,249쌍) 지지 vs *Paramecium* 297쌍 미지지로 보류. 동일 49/25 필터에서 Eli 251 vs LCA 249 일치. 건강한 RNA의 우점 바이러스(중앙값 healthy 80.67% vs macho 21.17%), batch-condition 교락, blank 부재 확인.

## Eli Opuntia pilot QC (`unclassified_meta_test/eli_pilot/{NL4CGS,KYZMNB}`)
- **NL4CGS**: 40개가 아니라 **45개 샘플**; 샘플 24·37–45(10개)는 library 실패(2만–30만 쌍, hostremoved 없음), 10·21은 정상의 ~1/4(약 850만 쌍).
- **KYZMNB rerun (10, 21, 22, 24)**: 새 library이나 10/21/22 파일에 원본 read 39–54%가 동일 서열로 중복 포함 → 10·21·22는 raw read 기준 중복 제거 후 원본 전체와 병합, 24는 rerun 단독 사용, 37–45는 재시퀀싱 권고.

## 시뮬레이션 (완료, 2026-11-19)
- 결과 `docs/reports/simulation_em_mi_20261119/`(alt 86·null 87, `cabe340`): 전역 귀무 FDR 0/87, 검정력 LCA 12.0 %, EM 11.4 %, MI 5.2 %(Barnard–Rubin df 영향).
- 원 실행 폴더 `runs/`(23 GB)는 `/home/wyim/.claude/jobs/d4415b8c/tmp/sim/runs`에만 존재(보존 여부 미결정).

## 백그라운드·대기 작업 (2026-12-02 확인)
- Pronghorn Slurm `6334185` (`OSD18/phyto_bact/10_rarefied/`, 43개 rarefied DA): 상태 확인 및 `s10_collect.py` 수집·보고 대기.
- 로컬 서브에이전트: 실행 중인 것 없음.

## 다음 단계
- 상세 실행 계획은 [TODO.md](TODO.md) Phase 2–4 참조(Pronghorn `6334185` 결과 수집 → Pronghorn 코드 복사본 동기화 → OSD18 `--taxa-uncertainty`/`--viroid`/`bleed-floor` 재실행).
