# panel-quant: fragment마다 후보 집합 하나, 그다음 equivalence class

**그림 설명.** `panel-quant`가 target과 decoy(대상이 아닌 read를 받아 내는 서열)로 이루어진 panel(정량 대상 서열과
decoy를 모은 reference)에 대해 read를 세는 방법이다. **a**, 예시 fragment(read pair 하나 또는 single read 하나)
열 개와 Bowtie 2가 보고한 alignment(read를 서열에 맞춘 자리), 그 점수. 가장 높은 점수의 alignment만 fragment의
후보 집합을 정한다. **b**, 후보 집합이 같은 fragment를 equivalence class(같은 후보 집합을 가진 read 묶음)로
모은다. ledger(feature에 세지 않은 fragment를 결과별로 적는 장부) 정책에서는 class마다 outcome이 하나다. **c**,
sample의 count. `--ambiguous ledger`(기본값)에서는 후보가 여럿인 class를 어느 feature(panel에서 한 생물로 세는
단위)에도 세지 않고, `--ambiguous em`에서는 그 fragment를 후보들에게 나눈다. 막대 그림은 세 feature를 비교한다.

## 단계

1. **align (a).** Bowtie 2가 `--sensitive -k 10`(`--preset`, `-k/--max-alignments`)으로 sample의 read를
   `panel/index`에, 곧 target과 decoy에 함께 align한다.
2. **가장 좋은 alignment (a).** mate(pair의 한쪽 read)마다 `AS`가 그 mate의 최고 점수와 같은 alignment만
   남긴다. 점수가 낮은 것은 무시한다(f01). read pair에서는 두 mate에서 남긴 alignment를 합친다.
3. **후보 집합 (a).** 남긴 서열을 하나씩 `seq2feature.tsv`에서 찾는다. 같은 feature의 서열 두 개는 후보 하나가
   된다(f02). feature와 decoy class를 정렬한 집합이 그 fragment의 class다. 빈 집합은 unmapped를 뜻한다(f10).
4. **equivalence class (b).** class별로 fragment를 세어 `equivalence_classes.tsv`(sample, candidates,
   fragments)에 쓴다. `unique_counts.tsv`에는 target이 하나뿐인 class가 들어간다.
5. **ledger 정책 (b, c).** target 하나: 그 feature에 센다. target 여럿: `ambiguous`. target과 decoy:
   `ambiguous_decoy`. decoy class 하나: `decoy_<class>`. decoy class 여럿: `decoy_mixed`. 후보 없음: `unmapped`.
   `--ambiguous ledger`에서 `counts.tsv`의 값은 정수다.
6. **EM 정책 (c).** `--ambiguous em`에서는 mapped class를 `em.expected_counts`로 fit한다(EM: 여러 후보에 맞는
   read를 추정 비율로 나누는 반복 계산). decoy도 후보로 경쟁한다. feature는 `counts.tsv`에 기대 fragment 수(소수
   6자리)를 받고, decoy class는 `ledger.tsv`에 받는다. 이때 `ambiguous`, `ambiguous_decoy`, `decoy_mixed`는 0이다.
7. **확인.** 두 mode 모두에서 sample의 outcome을 더하면 input fragment 수(여기서는 10)가 되어야 한다.

## 코드 위치

- `src/unclassified_meta/fragments.py`: `run_bowtie2`, `sam_fragments`, `best_refs`, `fragment_class`,
  `count_classes`, `outcome_of_class`
- `src/unclassified_meta/panel.py`: `quantify`, `_ledger_policy`, `write_class_tables`, `load_seq2feature`
- `src/unclassified_meta/em.py`: `expected_counts`, `round_preserving`
- `native/um-fragments`: 같은 counting loop를 가진 선택 사항 helper(Python이 불러 쓰는 별도 실행 파일)

## 한계

- 예시는 single read와 짧은 서열 이름(`c1`, `chr1`)을 쓴다. 실제 panel 서열의 이름은 `contig|...`, `ref|...`,
  `decoy|host:<name>|...`이다. A, B, C는 feature id를 대신한다.
- script는 package와 같은 시작점에서 plain EM으로 예시 class를 fit하고 tangent-plane bound(접평면으로 구한
  상한)에서 멈춘다. package는 같은 map을 SQUAREM(EM 가속법)으로 가속한다. 예시 결과를 `em.expected_counts`와 한 번
  비교했고, 기록되는 소수 6자리까지 모두 일치한다.
- 그리지 않은 것: `--reads-scope`, sample별 cache, `--imputations`, provenance seal(출력 폴더를 manifest로
  봉인하는 일).

실행: `~/miniconda3/bin/python alg08_equivalence_classes.py`
