# INTENTION — unclassified_meta (em-imputation 및 OSD18 후속 작업)

_최종 갱신: 2026-12-02_

## 왜 이 작업을 하는가
- Centrifuger로 분류하면 unknown(미분류) 리드가 너무 많고, 데이터베이스를 키우자니 메모리가 부족하다. 그래서 미분류 리드가 무엇인지 설명하려고 이 레포(unclassified_meta)를 만들었다.
- 사용자 목표(2026-11-18): 이 도구를 **centrifuger-quant와 합쳐서 차등 존재량(DE/DA)을 보고**, https://github.com/mourisl/centrifuger 와 https://github.com/FrederickHuangLin/ANCOMBC 를 고려해 **함께 쓸 수 있게** 하고, **DE와 중복(여러 후보에 걸린) 리드를 통계적으로 잘 처리하는 코드**를 만든다.

## 결정된 방향
- 애매한 리드(Centrifuger `-k` > 1, 패널 feature 간 동점)는 LCA나 버림 대신 **EM 최대우도로 분배**한다. 기본값(LCA, ledger 정책)은 바꾸지 않고 옵션으로 둔다(`--assign em`, `--ambiguous em`).
- 배정 불확실성은 **다중 대체(`--imputations M`) + Rubin 규칙(Barnard–Rubin df)** 으로 ANCOM-BC2 검정에 반영한다(`da --imputations`, `mi_results.tsv`).
- 같은 생물이 분류된 taxon 행과 패널 feature로 두 번 검정되지 않도록 **panel-taxonomy로 패널 서열을 같은 Centrifuger 인덱스로 분류해 taxon 행에 합친다**(`--panel-taxonomy`; 미분류 리드에 센 패널에서만).
- 구조적 0(2026-11-20 사용자 요구): ANCOM-BC2 자체 규칙(그룹 안 모든 샘플 count == 0, `neg_lb = FALSE`가 주 분석)을 그대로 쓰고, EM 분수 값을 바꾸거나 문턱을 두지 않는다. 대신 고유 리드·LCA·EM 기대값·imputation 근거를 나란히 보고(`detection`), 구조적 0 특징에는 LFC·SE·p를 만들지 않으며, imputation별 구조적 0 비율은 서술 지표로만 두고 Rubin 결합이나 p 값에 넣지 않는다. LCA의 구조적 0도 검출 한계·같은 생물의 다른 행을 확인하기 전에는 생물학적 부재로 쓰지 않는다.
- 다중검정 보정 기본값 BH(2026-11-20 사용자 결정, main `06a4ecd`).
- Barnard–Rubin 자유도: 표준 공식(mice) 유지, imputation이 일치해도 같은 공식(2026-11-20 사용자 결정, `4319f64`).
- 차등 분석 엔진은 ANCOM-BC2 유지(조성 편향 보정, plant 공변량·랜덤효과, Eli OSD 분석과 연속성).
- OSD 연구 설계 정정: **식물 3개체(P257, P262, P353)** × healthy/macho × 3 반복. DA 공식은 `condition + plant`이며, 실제 독립 생물학적 단위는 식물 3개(n=3)다.
- 저자: Won Yim <wyim@unr.edu>, AI trailer 없음. 커밋·푸시는 사용자 요청 시에만.

## 추가 요구 및 2026-11-30 파이프라인 확장 결정
- 서열 클러스터링(97/98/99 %)과 haplotype 재구성을 분리하고, PE150의 phasing 한계를 정직하게 보고한다(`strain-evidence`).
- EM 배정 불확실성을 전파한다: raw unique / EM 기대값 / bootstrap / 정규화 / 분류군 합산 행렬을 따로 두고, pair를 유지한 read bootstrap(진단 100, 최종 ≥ 500)과 realization을 쓴다(`em-uncertainty`).
- ANCOM-BC2·ALDEx2·LinDA를 같은 설계로 맞춰 교차 확인한다(`da-robustness`, `da-resolutions`). 문구는 **"Robust across three complementary differential abundance frameworks"**만 쓰고 "Validated by three independent statistical methods"는 쓰지 않는다.
- **전체 read robustness(`da-robustness --taxa-table`, `0ae2764`)**: unclassified read뿐 아니라 분류된 read + 패널 통합 테이블(`counts.tsv`, `unique_counts.tsv`, `imputations/`)까지 평가한다. 전체 테이블 read bootstrap(`taxa-uncertainty`) 구현 전까지는 bootstrap 안정도를 `not_assessed`로 두고, `high_confidence` 규칙은 완화하지 않는다(`docs/DESIGN_robustness.md` §4).
- **단위 수준 통계·비율 점검·rarefaction(`02ea235`, `e067a27`)**: `--unit` 단위 exact permutation/sign-flip(또는 Monte Carlo)과 paired/Welch t, `share_check.tsv`, `--rarefy-depth` / `--feature-subset`을 함께 출력한다. **이 지표들은 `high_confidence` 결론 규칙에 섞지 않고** 별도 열·보고서 절로 분리한다.
- **기준 그룹 정렬(`resolve_reference`, `e067a27`)**: R의 `factor()` 형변환·정렬 규칙과 일치하도록 Python에서 한 번 결정(모호한 텍스트 라벨은 `--reference-level` 요구)하고 primary·LOO·resampling·rarefaction 모든 R fit에 동일하게 전달한다.
- **LOO `#3` 보수적 규칙(2026-12-01, `e067a27`)**: 단위(식물) 하나를 뺐을 때 한 그룹의 해당 feature count가 전부 0이 되어(`zero_group_after_leaving_out`) 효과가 나지 않으면 "평가 불가"가 아니라 그 단위가 결과를 좌우한 것(`loo_zero_group`, `single_sample_driven`)으로 센다. 그 밖의 효과 미산출 fit은 `loo_untestable`로 제외하되, 절반 이상이 평가 가능해야 `replicate_consistency`를 인정한다. (필요 시 사용자가 완화 방향으로 변경 가능.)
- **교차 오염 바닥값(`bleed-floor`, `5c0b3d9`, `078556a`)**: lane별 기준 taxon(0 count 포함) 또는 `--absent-markers`로 샘플 간 누출률과 바닥값(`max(k·λ, Poisson upper quantile)`)을 추정해 `below_bleed_floor`·`structural_zero_bleed_aware`를 **근거로만** 보고한다(`detection --bleed-floor`는 opt-in). EM 값이나 ANCOM-BC2 구조적 0 규칙은 변경하지 않는다.
- **공개 저장소 이슈 정책(2026-11-30)**: `wyim-pgl/unclassified_meta` GitHub 이슈에는 코드·통계 결함만 올리고 연구 데이터나 비공개 수치는 포함하지 않는다.
- **Custom Centrifuger DB 방향(2026-11-23/24)**: `plantgenomicslab/centrifuger` fork를 `v1.2.0-pgl.1`(`59b231f`)로 고정하고, 단일 taxonomy snapshot과 virus+bacteria custom DB(주 분석) + `cfr_core_nt`(DNA)/`nr`(RNA) 보조 DB(이중 계수 금지)를 사용한다.

## 미결정 사항
- `integrate` (`3da9578`) 푸시 전 `docs/reports/osd18_caveats/REPORT.md` 28행 viroid 문장 수정 및 `origin/main` 푸시 승인(푸시 시 GitHub `#1`–`#9` 자동 종료).
- LOO `#3` 보수적 규칙 유지 여부(현재 엄격한 쪽으로 구현됨; 사용자 확인 시 변경 가능).
- MaAsLin 3(Nickols et al., Nat Methods 2026)을 `da-robustness`의 선택 방법으로 추가할지(2026-11-20 제안, 사용자 답 없음). 추가한다면 prevalence의 "있음" 기준(unique read ≥ 1 또는 EM 기대 read 하한)을 정해야 함. 제안: abundance 성분만 concordance에 넣고 `high_confidence` 규칙(세 방법)은 그대로.
- 전체 taxa table의 pair-preserving read bootstrap(`taxa-uncertainty`) 구현 착수 시점(`docs/DESIGN_robustness.md` §4).
- 시뮬레이션 원 실행 폴더(23 GB) 보존 여부.
- 변이체(strain) 수준 분석을 OSD18에 적용할지(현재 potexvirus-like 4개는 같은 종으로 합침).
- Eli pilot 실패 샘플(37–45) 재시퀀싱 여부 및 샘플 10·21·22 raw read 중복 제거 병합 진행 여부.
- `.ignore` 미추적 유지 및 `docs/reports/osd18_caveats/followup_20261130/tables/dna_all_genus_matched_counts.tsv.gz`(2.6 MB) 보관 여부.
