# contig가 얼마나 덮였는지, 그리고 contig에서 read를 어떻게 세는지

**그림 설명.** Stage 3(`run`)의 작은 계산 두 가지이다. (a) Host(숙주) layer: minimap2는 contig(read를 이어 붙여 만든 서열)의
alignment(서열을 reference에 맞춘 자리) 하나에 PAF 한 줄을 쓴다. 표와 interval(구간) 그림은 2,400 bp contig 하나의
toy(설명용으로 만든) 줄 4개를 보인다. 겹치는 interval을 합치고(파란색), 합친 길이를 contig 길이로 나눈 것이 cover(contig에서
덮인 비율)이다. match가 가장 많은 줄이 best hit(가장 좋은 맞는 자리)과 identity(서열 일치율)를 준다. (b) Read-back(read를 contig에
다시 맞추는 단계): Bowtie 2가 sample마다 read를 contig에 align한다. 표는 toy read pair 5개의 SAM record와, pair마다 어느
contig로 세는지를 보인다. 막대는 그 결과인 category별 fragment(read pair 하나 또는 single read 하나) 수이다.

## 단계

1. **Contig를 host에 align한다 (panel a).** `minimap2 -x asm20 --secondary=no -c <host.fa> <contigs>`. host genome마다
   PAF file 하나이다. 쓰는 열: 1 query, 2 query 길이, 3 start(0-based), 4 end, 6 target,
   10 matches, 11 alignment block 길이.
2. **Interval.** 한 줄은 contig 위의 1-based interval start+1 .. end가 된다(표의
   "interval" 열).
3. **합치기.** interval을 정렬한다. 지금 block과 겹치거나 맞닿는 interval은 그 block을 늘이고,
   아니면 새 block을 시작한다. 줄 1과 2는 1-1,300(1,300 bp)으로, 줄 3과 4는 1,589-2,400
   (812 bp)으로 합쳐진다. target 서열이 무엇이든 그 contig의 모든 줄을 합친다.
4. **Cover.** (1,300 + 812) / 2,400 = 0.88.
5. **Best hit과 identity.** match가 가장 많은 줄(줄 1, chr3, 860 matches)이 hit이 된다.
   identity = 100 x matches / block = 100 x 860 / 905 = 95.03 %. identity는 보고만 하고 threshold(기준값)는 두지 않는다.
6. **판정.** Cover >= 0.5 (`thresholds.host.min_cover`)이면 category는 `host:<name>`이다.
7. **Read-back (panel b).** `bowtie2 --very-fast --no-hd -x contigs -1 R1 -2 R2` (`readback_preset`). sample마다
   subsample한 read를 모든 contig에 맞춘다. SAM stream은 read 이름으로 묶는다. read pair 하나
   (또는 single-end read 하나)가 fragment 하나이다.
8. **Fragment 하나에 contig 하나.** unmapped(0x4), secondary(0x100), supplementary(0x800)인 record와
   RNAME이 `*`인 record는 건너뛴다. fragment는 mate 1의 contig로 간다. mate 1이 align되지 않았으면 mate 2의
   contig로 간다(p3). 두 contig에 걸친 pair는 mate 1의 contig로 한 번만 센다(p2). alignment가 없는 pair는
   세지 않는다(p4).
9. **Category별.** 수는 contig의 category별로 더한다. `not_assembled` = 쓴 read - align된
   fragment = 5 - 4 = 1. 본 fragment 수는 Bowtie 2가 보고한 read 수와 같아야 한다.
   Bowtie 2 log에 그 read 수 요약이 없으면 단계가 멈춘다.

## 코드 위치

- `src/unclassified_meta/classify.py`: `merged_cover`, `parse_paf_cover`, `parse_paf_cover_python`,
  `Classifier.layer` (`host` 분기)
- `src/unclassified_meta/fragments.py`: `sam_fragments`, `primary_target`, `count_primary`, `run_bowtie2`
- `src/unclassified_meta/readback.py`: `build_index`, `count_sample`, `read_counts`, `category_counts`
- `src/unclassified_meta/pipeline.py`: `run` (read-back 부분)

## 입력과 재현

`input/`의 toy data: `host_cactus.paf`(PAF 4줄), `readback.sam`(header 없는 SAM record 10개),
`contig_category.tsv`, `options.tsv`. 실행: `~/miniconda3/bin/python alg06_readback_paf_cover.py`.

script는 package를 import하지 않는다. toy 결과는 이 worktree의 코드와 맞춰 보았다(native
helper(Python이 불러 쓰는 별도 실행 파일)를 build하지 않아 Python 코드가 돌았다). `classify.parse_paf_cover_python`은 cover 0.88, hit chr3, identity 95.03을
준다. `fragments.count_primary`는 5개 가운데 2개와 2개의 fragment를 준다. `readback.category_counts`는 virus 2,
host:cactus 2, not_assembled 1을 준다.

## 한계

- cover는 그 host genome의 어느 target에 align된 구간이든 센다. identity는 한 줄에서만 온다. 그래서
  contig는 서로 다른 chromosome에 그저 그런 alignment 여러 개만으로도 통과한다.
- `merged_cover`는 BLASTN layer(rRNA, organelle)에서도 identity와
  E-value를 통과한 alignment에 쓴다. 그 쓰임은 slide 5에 있다.
- read-back은 mate마다 alignment 하나만 둔다(`-k` 없음). 여러 contig에 맞는 read는 Bowtie 2가 보고한
  contig로 센다. equivalence class(같은 후보 집합을 가진 read 묶음)와 EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복
  계산)을 쓰는 경쟁 계수는 `panel-quant`(`count_classes`, `count_features`)의 일이고 이 slide에는 없다.
- 그리지 않은 것: 선택 사항인 native helper `um-paf`와 `um-fragments`. 같은 숫자를 돌려준다.
