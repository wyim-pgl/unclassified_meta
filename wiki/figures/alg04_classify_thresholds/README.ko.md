# read를 하나씩 분류한 뒤, 두 threshold를 넘는 배정만 남긴다

**그림 설명.** pipeline(여러 단계를 이은 처리 흐름)의 Stage 2이다. (a) `classify-reads`는 sample마다 Centrifuger를 돌리고 read별
출력을 그대로 둔다. 출력은 배정 하나에 한 줄이다. read 8개의 toy(설명용으로 만든) 줄 10개로 규칙을 보인다. 한 줄은 서열과
taxon(분류군)을 가리키고 score와 hit length(read에서 reference와 맞은 길이)가 `--min-score`와 `--min-hitlen`에 이를 때
받아들인다. read 하나는 classified, low score, unclassified 중 하나가 된다. (b) 뒤집은 control read(서열을 뒤집어 만든 대조
read)는 어느 genome과도 맞지 않는다. 그래서 어떤 threshold(기준값)에서 여전히 분류되는 control read의 비율이 chance-hit
rate(chance hit, 곧 우연히 생긴 배정의 비율)이다. plot은 toy control read 200개와 toy real read 200개로 구한 이 비율과, 거기서
나온 FDR(거짓 발견 비율) 상한, 그리고 `--min-hitlen auto`가 고르는 cell(threshold 조합 하나)을 보인다. (c) `classify-audit`는
고른 threshold를 넘는 read의 비율과, 그 가운데 우연을 넘는 몫(beyond chance)을 보고한다.

## 단계

1. **분류 (panel a, box).** `classify-reads --centrifuger-db PREFIX`는 sample마다
   `centrifuger -x PREFIX -k 5 --hitk-factor 40 -t 8 -1 R1 -2 R2`(single-end는 `-u R1`)를 돌리고
   `reports/<sample>.cfr.tsv`를 쓴다. 옵션: `-k/--max-assignments`(기본 5), `--hitk-factor`(40), `-t`(8).
2. **배정 하나에 한 줄 (panel a, 표).** 열은 8개이다: `readID seqID taxID score 2ndBestScore
   hitLength queryLength numMatches`. 배정이 여러 개인 read는 줄이 여러 개 이어진다(r2, r6).
3. **줄마다 받아들일지 정한다.** `seqID`가 `unclassified`가 아니고, `taxID`가 0이 아니고,
   `score >= --min-score`(기본 0)이고 `hitLength >= --min-hitlen`(`classify-reads`의 기본 25)이면 그 줄을 받아들인다. r4는
   hit length가 28이라 받아들인다. r5(22)와 r6(20)은 받아들이지 않는다.
4. **read마다 상태 하나.** Classified: 받아들인 줄이 하나 이상 있다. Low score: 배정은 있지만 받아들인 줄이 없다.
   Unclassified: 배정이 없다. classified read는 taxon별로 센다(`taxa-table --per-read`). low-score read와 unclassified read는
   `run`이 추출해 assemble(read를 이어 붙여 contig를 만드는 일)한다. 그래서 모든 read는 정확히 한쪽에만 속한다.
5. **요약.** `classify_summary.tsv`에는 `total_reads`, `classified_reads`, `low_score_reads`,
   `no_hit_reads`, `unclassified_reads`(= low score + no hit)가 있다. 예에서는 8, 4, 2, 2, 4이다.
6. **Control read (panel b, box).** `control-reads`는 뽑은 read를 뒤집은 사본을 쓴다. reverse-complement가 아니라 순서만
   뒤집는다(`--n-reads 100000`, `--seed 11`, read ID 앞에 `CTRL_`). 사용자가 같은 index와 같은 옵션으로 이를 분류한다.
   `control-summary`는 `--min-score-grid` x `--min-hitlen-grid`의 모든 cell에서
   (`--min-hitlen-grid auto` = 0, 18, 20, 22, 24, 25-30, 32, 35, 40) 배정이 하나라도 남는 control read를 센다. 이것이
   chance-hit rate C이다. real read도 함께 주면(같은 file, `--real-per-read` 또는 `--real-reports`) 분류된 real read의
   비율 R, 우연을 넘는 몫 (R - C) / (100 - C), 그리고 상한 FDR upper = 100 x C / R을 더한다.
7. **Cell 고르기 (panel b, plot과 글).** `--min-hitlen auto --control-summary DIR_OR_TSV`는 seal(출력 폴더를 manifest로
   봉인하는 일)된 `control_summary.tsv`를 읽는다. 그 안에 real read가 있으면 C <= `--auto-target-pct`(1.0), R > 0,
   FDR upper <= `--auto-target-fdr-pct`(1.0)인 cell이 후보이다. 후보 가운데 우연을 넘는 real read의 몫이 가장 큰 cell을
   고른다. 같으면 C가 낮은 쪽, 그다음 score가 낮은 쪽, 그다음 hit length가 짧은 쪽이다. real read가 없으면
   C <= target인 cell 가운데 가장 덜 엄격한 것을 고른다(score가 가장 낮은 것, 그다음 hit length가 가장 짧은 것).
   `--min-score N`을 주면 그 score의 cell만 본다. toy data: hit length 25에서 C는 1.0 %이지만 FDR
   upper는 1.33 %이다. 27에서는 C가 0.5 %, FDR upper가 0.68 %이다. 그래서 `auto`는 27을 준다(control read만으로는 25가
   된다). `control-summary`는 자기 옵션 `--target-pct` / `--target-fdr-pct`로 같은 cell에 `recommended`를 표시한다.
   선택은 table의 count에서 다시 계산한 정확한 분수로 한다. 정확한 분수 열이 있는 table에서
   저장된 반올림 값이 다시 계산한 값과 1e-3 넘게 다르면
   거부한다. `control-summary`를 다시 돌려야 한다.
8. **`auto`를 받는 command.** `run`, `extract`, `taxa-table --per-read`, `panel-taxonomy`, `classify-audit`,
   `full-pipeline`이다. `classify-reads`는 숫자만 받는다(기본 25). `full-pipeline`은 보정된 값으로
   `classify_summary.tsv`를 다시 쓴다.
9. **Audit (panel c).** `classify-audit --reports reports.tsv --min-hitlen auto --control-summary DIR`은
   `classification_audit_by_sample.tsv`를 쓴다. 인용할 숫자는 `classified_reads`와 `beyond_chance_classified_pct` =
   (classified % - chance %) / (100 - chance %)이다. `unfiltered_any_hit_reads`는 threshold 아래의 read도
   세므로 인용하지 않는다. 예: threshold 27, read 8개 중 4개가
   classified, chance 0.5 %, beyond chance 49.7 %.

## 코드 위치

- `src/unclassified_meta/classify_reads.py`: `classify_reads` (Centrifuger 명령, `classify_summary.tsv`)
- `src/unclassified_meta/extract.py`: `_iter_centrifuge`, `centrifuge_reads` (줄과 read의 규칙),
  `parse_centrifuge`, `parse_kraken2`, `parse_classifier`
- `src/unclassified_meta/control.py`: `reverse_fastq`, `make_controls`, `_read_hits`, `_Grid`, `_file_grids`, `summarise`,
  `parse_min_hitlen_arg`, `resolve_auto_thresholds`, `resolve_cli_thresholds`, `HITLEN_AUTO_GRID`
- `src/unclassified_meta/classify_audit.py`: `_audit_one_sample`, `_attach_control_columns`
- `src/unclassified_meta/cli.py`: `_threshold_args`, `classify-reads`, `control-reads`, `control-summary`의 기본값
- `tests/test_auto_min_hitlen.py`
- README 11절

## 입력과 재현

숫자는 모두 `input/`의 toy data이다: `per_read.tsv`(read 8개, 10줄), `control_per_read.tsv`(control
read 200개. 80개는 가장 긴 hit length가 16-31이고 120개는 배정이 없다), `real_per_read.tsv`(보정에 쓰는 real read 200개.
180개에 배정이 있다), `options.tsv`(그림에 쓴 옵션 값). toy file의 score는
(hitLength - 15)^2이다. 그럴듯해 보이게 한 값일 뿐이고 pipeline 코드에서 가져온 것이 아니다. 실행:
`~/miniconda3/bin/python alg04_classify_thresholds.py`.

script는 package를 import하지 않는다. toy 결과는 이 worktree의 코드와 맞춰 보았다(native
helper(Python이 불러 쓰는 별도 실행 파일)를 build하지 않아 Python 코드가 돌았다). `extract.parse_centrifuge(per_read.tsv, 0, 25)`는 read 8개, classified 4개,
low score 2개를 준다. control file과 real file에 `HITLEN_AUTO_GRID`로 돌린 `control.summarise`는 cell마다 같은 C, R,
FDR upper를 주고 hit length 27을 추천한다. `control.resolve_auto_thresholds`는 27을 돌려준다(real read가 없는 summary에서는
25). `classify_audit.run_classify_audit(min_hitlen="auto")`는 classified 4개, chance 0.5 %, beyond chance
49.7487 %를 준다.

## 한계

- plot은 score 0에서 hit length 18-30만 보인다. grid의 cell 0, 32, 35, 40은 뺐다(C가 0에서 40 %이고
  32부터 0 %인데, log 축으로는 그릴 수 없다). `control-summary`는 기본으로 score만 훑는다
  (`--min-score-grid 0,16,...,300`, `--min-hitlen-grid 0`). hit-length grid는 따로 지정해야 한다.
- `--min-hitlen`의 기본값은 `classify-reads`, `classify-audit`, `full-pipeline`에서 25이고, `run`,
  `extract`, `taxa-table --per-read`, `panel-taxonomy`에서 0이다. 한 분석의 모든 단계에 같은 값을 준다.
- 그리지 않은 것: 둘째 추정값 `empirical_fdr_pct`(FDR upper에 분류되지 않은 real read의 비율을 곱한 것),
  control file과 real file 여러 개가 sample 이름으로 일대일로 짝지어질 때 read 수로 가중한 chance-hit rate
  (짝이 맞지 않는 file은 합쳐서 구한 비율을 쓴다), seed를 고정한 real read subsample
  (`--max-real-reads-per-file N`, `--seed 11`), file을 병렬로 읽기(`-t`), `classify-audit`의 cohort별
  control summary.
- Kraken2 출력에는 score와 hit length가 없다. `C`는 classified, `U`는 unclassified이고 threshold는
  거부된다. Kraken2의 control summary에는 cell이 하나뿐이다.
- 그리지 않은 것: `classify-audit`의 hit-length 구간과 fallback taxID(NCBI 분류군 번호), threshold로 거른 `centrifuger-quant`
  report, native helper `um-fragments`(read별 출력 parsing과 `control-grid` 계수), 출력 폴더마다
  하는 seal.
