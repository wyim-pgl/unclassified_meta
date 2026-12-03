# TODO — unclassified_meta (전체 실행 계획)

_최종 갱신: 2026-12-03. 관련 이슈는 [ISSUE.md](ISSUE.md), 현재 상태는 [resume.md](resume.md)._

## Phase 1 — 완료(`integrate` → `origin/main` · `origin/em-imputation` 푸시)
1. [REPORT.md](docs/reports/osd18_caveats/REPORT.md) L28 교정 + `MANIFEST.json` sha256 갱신, 신규 개발·테스트 보강분 커밋 후 `origin/main` 및 `origin/em-imputation`에 반영 완료(GitHub `#1`–`#10` 종료 기준).

## Phase 2 — Pronghorn 결과 수집 및 새 파이프라인 재실행
3. `phyto_bact` rarefied bacterial DA 결과 수집·보고: Pronghorn `OSD18/phyto_bact/10_rarefied/`(Slurm `6334185`) 완료 확인 후 `s10_collect.py` 결과를 정리해 보고한다.
4. Pronghorn 코드 복사본(`em_code_v4` 등, 커밋된 트리에서 rsync + `COMMIT` 파일)을 최신 `main`/`integrate`로 동기화하고 OSD18을 재실행한다:
   - `da-robustness --taxa-table`: 전체 분류+패널 통합 테이블(`taxa_{S,G}_em_v2/merged/` 등)을 대상으로 `--unit plant`, `share_check.tsv`, `--rarefy-depth` 재실행(기존 `rob/da98_res`의 unclassified 전용 0.6% 한계 해소).
   - `bleed-floor` 재실행(`078556a`에서 스키마·계산 변경됨; `--absent-markers`에 예: macho의 tobamovirus 등 활용) 및 `detection --bleed-floor` 연동.
   - (선택) `--extra-virus-fasta`에 *Opuntia viroid 2*(PP579661.1), *Opuntia potexvirus A* / *Opuntia virus X* 게놈 반영 재실행 검토.

## Phase 3 — 후속 코드 개선(구현 완료분 외 잔여 백로그)
5. (`#10`·`taxa-uncertainty`·`3a`·핵심 Eli caveat 대응은 로컬 구현·테스트 완료 — 아래 `## 완료` 참조.)
6. 잔여 Eli caveat 선택 보완 검토:
   - `download-refs` / `--host` 인간 T2T decoy 기본 번들·자동 권장 가이드 추가 여부.
   - 관심 taxon(예: phytoplasma) 경쟁 참조(엽록체·미토콘드리아·근연 Mollicutes) BLAST 재검증 전용 단계 추가 여부.

## Phase 4 — Pilot/DB·기존 분석 백로그 및 결정 대기
8. Eli pilot(`eli_pilot`) 병합 및 Custom Centrifuger DB 구축 진행:
   - NL4CGS 샘플 10·21·22는 KYZMNB rerun에서 raw read 기준 중복 제거 후 원본과 병합, 샘플 24는 rerun 단독 사용, 샘플 37–45 재시퀀싱 여부 결정.
   - Custom virus+bacteria Centrifuger DB 구축 및 pilot 실행(기존 미확정 수치: PCR 양성/음성/hold-out 통과 조건, decoy 포함 여부, 3단계 reconciliation CLI 구현 여부 확정).
9. 기존 미결 분석/검토 항목:
   - MI 결합 df 확인(ISSUE `3c`): `em.df_from_p` / `da.combine_imputations`가 표준 Barnard–Rubin 공식을 따름을 코드 검증 완료(작은 df는 sparse 특징의 작은 완전데이터 잔차 df와 높은 FMI 때문이며, 실데이터 ANCOM-BC2 feature별 dof 비교만 선택 확인으로 남음).
   - 패널(unclassified assembly)과 classified 배경 분할 점검: `above_rank`·`no_taxid` 상위 패널 특징 및 대형 collapse contig의 taxon/chimera 점검, 배경+패널 이중 행 목록화 → ISSUE `2d`.
   - 시뮬레이션: 실데이터형 모호성 시나리오(우세 분류군의 저빈도 자매종, 상위 계급 리드 집중, 조건 전용 특징, dof NA 특징) 추가 및 `runs/` 23 GB 보존 여부 결정(ISSUE Waiting `6`).
   - Codex 재검토(round 12): 구 round-11 미검토분 + 이후 통합 변경(`5c0b3d9`..`e067a27`) 포함 → ISSUE `4`.
10. 사용자 결정 대기 항목: LOO `#3` 보수적 규칙 유지 여부, MaAsLin 3 추가 여부(ISSUE Waiting `7`), `.ignore` 미추적 유지 및 `dna_all_genus_matched_counts.tsv.gz`(2.6 MB) 보관 여부.

## 완료
- 2026-12-03 (`integrate` 푸시, `origin/main`·`origin/em-imputation` 반영): [REPORT.md](docs/reports/osd18_caveats/REPORT.md) L28 및 `MANIFEST.json` 수정·검증; `taxa-uncertainty` + `equivalence_classes.tsv` 및 `da-robustness --taxa-uncertainty` 구현; `--viroid` + 말단 원형성 검출(`detect_circular_overlap`) + `< 1 kb`/`protein_only` 플래그 + `contamination_qc.tsv`(taxID 9606 경고) + `hit_evidence.tsv`(`short_hit_only` 경고) 구현; `da --imputations` 병렬 실행(`3a`) 구현; `#10` 잔여 테스트·신규 테스트 추가 및 문서 갱신(로컬 전체 테스트 **474 passed**, 37분 00초).
- 2026-11-30 `3da9578` (`integrate`): GitHub 이슈 `#1`–`#9` 및 `#10` 일부 수정 완료·병합(로컬 457 passed, 17분 51초; `12575df`, `078556a`, `e067a27`).
- 2026-11-30 `ed9eb0b` / `4da7723`: 파이프라인 4대 결함 수정 구현·통합(`5c0b3d9` `bleed-floor`, `02ea235` 단위 수준 통계·share check·rarefaction, `0ae2764` `da-robustness --taxa-table`).
- 2026-11-30 `deff507` + Opus 검토·`caveat_check`·`phyto_bact`: OSD18 caveat 및 4대 주장 검증 완료(Tobamovirus 감소 확정, Umbra-like 기각, Phytoplasma 미검출, 36개 속 DNA DA 철회, *Opuntia viroid 2* 392-nt 원형 contig 발견, RNA `kreport` `s09_composition.py` 수정, Host QC 및 *Aureobasidium*/*Paramecium*/합성 대조 완료).
- 2026-11-30 `9e3e92f` (`a9de293`): leave-one-out fit 효과 미산출 시 `not assessed` 처리(이후 `e067a27`의 엄격 규칙으로 보완).
- 2026-11-26–30: Eli pilot NL4CGS(45 샘플)·KYZMNB rerun QC 및 중복 read 규명 완료.
- 2026-11-25: OSD18 robustness 확장(`6331075–82`, unclassified read 98% 기준) 실행·요약 완료.
- 2026-11-24: Centrifuger fork `plantgenomicslab/centrifuger` `v1.2.0-pgl.1`(`59b231f`, 문서 `f8f60e3`) Pronghorn 빌드·테스트(quant 17·custom taxon 16·doc check) 및 wiki/PR #114 반영 완료.
- 2026-11-23 `734c77e` / `90d96d8`: OSD18 v2 실행·EM 표 차이 보고서(`em_table_diff_20261123`) 및 `main`·`em-imputation` 푸시.
- 2026-11-19–20 (`cabe340`..`ace3467`): EM·MI·BH 기본값·Barnard–Rubin df·구조적 0/`detection`·robustness 확장(`4603112`)·EM 속도 개선(`3a3c95e`)·시뮬레이션 완료.
