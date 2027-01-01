# Zymo mock community: 어느 단계가 각 kit species를 되찾는가

**그림 설명.** benchmark(정답을 아는 자료로 하는 성능 시험) script `benchmarks/metagenomics_eval/zymo_decomposition.py`이며,
숫자는 지어낸 예이다. Zymo mock community(조성을 아는 균주를 섞어 만든 표준 시료)를 쓴다. (a) reference
제목이나 taxID(NCBI 분류군 번호)가 kit species(Zymo 제품에 들어 있는 종)인지 정하는 규칙의 순서를 제목 여덟 개에 적용했다. 마지막 열은 판정한 규칙의
번호이다. (b) 입력 fragment(read pair 하나 또는 single read 하나) 1,000개인 sample 하나: baseline classifier(read를 분류군에
배정하는 프로그램), 더 큰 database, assembly(read를 이어 붙여 contig를 만드는 일)와 panel(정량 대상 서열과 decoy를 모은
reference)을 거친 뒤의 kit species별 count, 각 종의 recovery stage, rank(종, 속 같은 분류 단계)에서 배정되지 않은 나머지,
expected share에 대한 L1 오차.
(c) expected share와, baseline 및 assembly 뒤에 찾은 share. (d) expected share는
sample 또는 mixture label(even, log)로 찾는다.

## 단계

1. 대응 (`_match_kit_species`). 규칙 1: 제목에 virus, phage, plasmid, satellite, viroid,
   transposon 단어가 있거나 taxID가 12450이면 kit species가 아니다. 규칙 2: taxID가 있으면 taxID가 정한다. 알려진
   strain taxID는 그 species taxID로 바꾼 뒤(511145 -> 562) kit 목록에서 찾는다.
   `--nodes`가 있으면 `nodes.dmp`의 경로에서 species를 찾는다. lineage 이름 가운데 kit species가 있어도
   인정한다. 그 밖의 taxID는 kit species가 아니다. 규칙 3: taxID가 없고 제목에 `-like`가 있으면
   거부한다(panel bin(같은 생물에서 온 것으로 묶은 contig 집합)에는 "<title>-like"라는 이름이 붙는다). 규칙 4: 제목이 kit 이름이나 동의어여야 한다
   (`Lactobacillus fermentum` -> `Limosilactobacillus fermentum`). 이름만 있거나, 이름 뒤에 strain 표기가 올 수 있다
   (`str.`, `strain`, `subsp.`, 숫자가 든 token, 또는 `EGD-e` 같은 표기). 이름 뒤에 오는 평범한 대문자 시작
   단어는 strain 표기가 아니다.
2. script는 코드에서 옮겨 온 정규식으로 이 규칙들을 `input/labels.tsv`에 적용한다.
3. 한 kit species에 대응하는 모든 feature(panel에서 한 생물로 세는 단위)의 count를 단계마다 sample별로 더한다
   (`_profile_species_lookup`). 모든 단계가 같은 입력 총수를 보고해야 하며, 이 값이 분모이다.
4. `recovery_stage` (`decompose_zymo`): baseline count가 `--min-count`(기본값 1.0) 이상이면
   `baseline_detected`, 아니면 `--expanded-db` count가 그 이상일 때 `db_expansion_only`, 아니면
   `--assembly` count가 그 이상일 때 `assembly_recovered`, 그것도 아니면 `still_missed`이다. 예: 두 종은
   baseline에서, 한 종은 더 큰 database에서, 한 종은 assembly 뒤에 나온다.
5. 어떤 kit species에도 대응하지 않는 feature는 extra candidate이다: `non_kit_taxon`, `sequence_only_unresolved`
   (panel class unmatched, like, protein_like), `unresolved_at_rank`. rank에서 배정되지 않은 수 = 입력
   - kit count - `non_kit_taxon` count: baseline에서 1,000 - 440 - 10 = 550, assembly 뒤에는 78.
6. Expected share (`--expected-tsv`, 열 `expected_read_prop`; `_match_expected_row`): sample 이름을 적은 행이
   하나 있으면 그 행을 쓴다. 없으면 sample이 비어 있고 `mixture`가 `--mixtures sample=even|log`로 준 sample의 label과
   같은 행을 쓴다(대소문자 무시). 맞는 행이 없으면 오차는 NA로 남는다.
7. `read_prop_l1_<step>` = kit species에 대한 |count / input - expected_read_prop|의 합:
   이 예에서 0.560 (baseline), 0.345 (더 큰 DB), 0.090 (assembly).

## 코드 위치

- `benchmarks/metagenomics_eval/zymo_decomposition.py`: `normalize_species_label`, `_match_kit_species`,
  `REFERENCE_SUFFIX_RE`, `STRAIN_DESIGNATION_RE`, `LIKE_LABEL_RE`, `NON_TARGET_ORIGIN_RE`,
  `_profile_species_lookup`, `_unresolved_category`, `_resolve_stage_totals`, `_load_expected_table`,
  `_match_expected_row`, `decompose_zymo`, `main`
- `benchmarks/metagenomics_eval/adapters.py`: `UNRESOLVED_CLASSES`, `MethodProfile`
- `benchmarks/metagenomics_eval/README.md`

## 한계

- 모든 count와 expected share는 지어낸 것이다(kit species 열 개 중 네 개). 실제 kit 비율은
  보여 주지 않는다. script는 `zymo_decomposition.py`를 실행하지 않았다.
- `zymo_decomposition.py`는 Zymo kit에 포함된 10개 species를 평가한다.
- script의 대응 함수에는 `--nodes` taxonomy 탐색과 lineage 규칙이 빠져 있다.
- 이 분해에는 host(숙주)나 decoy(대상이 아닌 read를 받아 내는 서열) class가 없다. 채점 rank에서 판정이 없는 fragment는
  나머지 하나로 묶인다. detection precision, recall, Bray-Curtis, RMSE, Spearman, decoy rate는
  `score_benchmark.py`의 것이고, 이 script는 Zymo sample이 아니라 합성 mock cohort를 채점한다.
- 뺀 내용: `expected_genome_prop`(저장만 하고 오차는 계산하지 않음), 외부 profile(`--external`),
  `assembly_unique_count`, `reconciliation_status`, 봉인된 출력(`zymo_species_decomposition.tsv`,
  `zymo_extra_candidates.tsv`, `zymo_summary.tsv`, `zymo_report.md`).
