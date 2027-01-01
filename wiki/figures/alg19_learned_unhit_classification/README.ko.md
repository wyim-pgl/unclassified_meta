# database hit이 없는 contig를 위한 학습 기반 evidence layer

**그림 설명.** 제안 단계의 설계이며, 지금 실행되는 것은 panel a뿐이다. (a) 구현된 census(hit 없는 contig를 세는 집계):
contig(read를 이어 붙여 만든 서열)의 category가 `unclassified`이고 best hit이 비어 있으면 "no hit"으로 센다. toy run에서는
contig 8개 중 3개가 no hit이고, 사용된 unclassified read(classifier가 배정하지 못한 read) 4,000개 중 180개(4.5%)를 가져가
gate(다음 단계로 갈지 정하는 조건)를 통과한다. (b) 제안된 layer: 서열로 학습한 공개 model이 no-hit contig와
open reading frame(stop codon 사이의 읽기 틀)에 label을 붙이고, 그 결과를 `hit_evidence.tsv`의 별도 열에 쓴다.
(c) 제안이 고정하는 제약, 그리고 reference에서 빼 둔 held-out(학습에 쓰지 않고 남겨 둔) taxa(분류군)에서 alignment(read를
서열에 맞춘 자리)만 쓴 경우와 alignment에 학습 layer를 더한 경우를 비교하려는 계획.

## 단계

1. `python benchmarks/domain_repro/unhit_and_merge_audit.py unhit-census --run LABEL=RUN_DIR -o OUT`은 각 run의
   seal(출력 폴더를 manifest로 봉인하는 일)된 `contigs/contigs.fa`, `tables/contig_category.tsv`,
   `tables/contig_counts.tsv`, `tables/input_summary.tsv`를 읽는다(panel a, file sheet).
2. `category == unclassified`이고 `best_hit`이 비어 있는 contig가 "no hit"이다(panel a, 표의 c5, c6, c8 행).
3. census는 이 contig들에 다시 mapping된 read를 더해 `input_summary.tsv`의 `reads_used`로 나눈다
   (실제로 assemble(read를 이어 붙여 contig를 만드는 일)된 read 수. 이 열이 없으면 `unclassified_reads`). 또한
   아미노산 `--min-orf-aa`(기본 60)개 이상인 six-frame open reading frame을 센다(`--orf-mode stop_to_stop`).
4. gate(panel a, box): 비율이 `--min-unhit-read-pct`(기본 2.0) 이상이거나 no-hit contig 수가 `--min-unhit-contigs`
   (기본 25) 이상이면 `proceed_to_ml_evidence_eval`, 아니면 `stop_small_unhit_pool`이다. 출력은
   `unhit_contig_census.tsv`, `unhit_contigs_detail.tsv`이며 seal된다.
5. 제안(panel b): 후보 공개 model을 no-hit contig와 open reading frame에만 실행하고, 그 label을 `hit_evidence.tsv`의
   별도 열로 더한다. model 이름, version, weight hash는 `provenance.json`에 기록한다.
6. 제안(panel c): 옵션을 켜든 끄든 count, EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산) 값, 기존 call을
   똑같이 유지하고, layer가 있을 때와 없을 때의 recovery와 잘못된 배정을 held-out 수준별로 비교한다.

## 코드 위치

- `benchmarks/domain_repro/unhit_and_merge_audit.py`: `run_unhit_census`, `count_6frame_orfs`, `build_parser`
  (옵션과 기본값).
- `tests/test_unhit_and_merge_audit.py`(gate 값).
- 학습 layer의 코드는 없다. `hit_evidence.tsv`는 `src/unclassified_meta/taxa.py`가 쓴다.

## 한계

- 학습 layer, 그 옵션 이름, 출력 열은 구현되어 있지 않다. panel b와 c는 열려 있는 issue
  "learned classification for contigs/ORFs with no hit"을 따른다. 이름이 나온 tool 종류는 후보일 뿐이다.
- panel c 표의 label은 `input/contigs.tsv`에 직접 적어 넣은 예시 값이며 model 출력이 아니다.
- toy는 contig가 너무 적어 contig 수 threshold(기준값)를 넘지 못한다. read 비율만으로 통과한다.
- open reading frame은 언급만 하고 toy에서는 세지 않는다(`input/`에 서열이 없다).
- 이 slide를 위해 census script는 읽기만 했고 실행하지 않았다. gate 계산은 slide script에서 다시 구현했다.
