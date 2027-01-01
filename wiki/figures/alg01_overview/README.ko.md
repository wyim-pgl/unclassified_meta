# raw read에서 differential abundance까지 다섯 stage

**그림 설명.** (a) `full-pipeline`의 다섯 stage. Stage 1에서 3까지는 각각 command 하나(`preprocess`,
`classify-reads`, `run`)이고 상자는 그 안의 단계다. Stage 4와 5에서는 상자 하나가 command 하나이고, 오른쪽에
그 command가 쓰는 폴더를 적었다. 점선 상자는 선택 사항이다. 각 stage 아래의 종이 모양은 seal(출력 폴더를
manifest로 봉인하는 일)된 출력이고, 다음 stage가 이것을 읽는다. (b) RNA mode인 예시 sample 하나의 read pair.
왼쪽 막대는 raw pair 10,000개를 Stage 1에서 제거된 pair와 clean pair 4,000개로 나눈다. 오른쪽 막대는 그
4,000개를 classifier(read를 분류군에 배정하는 프로그램) 쪽과 panel(정량 대상 서열과 decoy를 모은 reference)
쪽으로 나누고, 여섯 부분을 더하면 다시 전체가 된다.

## 단계

1. **Stage 1, `preprocess`.** fastp가 read를 다듬고 low-complexity read(같은 염기가 반복되는 단순한 read)를 버린다. DNA mode에서는 Bowtie 2 `--local`이 read를 host(숙주)
   index에 맞추고, 두 mate(pair의 한쪽 read)가 모두 unmapped(맞는 자리가 없음)인 pair만 남는다. RNA mode에서는
   BBDuk와 SortMeRNA가 rRNA read를 제거하고, 이어서 STAR가 host genome에 맞춰 unmapped read만 남긴다.
   `--organelle-index`나 `--organelle-species`를 주면 두 mode 모두에서 Bowtie 2가 host organelle read도 제거한다. 출력:
   `01_preprocess/` (`clean_reads/`, `samplesheet.clean.tsv`, `preprocess_summary.tsv`).
2. **Stage 2, `classify-reads`.** Centrifuger가 read마다 배정을 최대 5개까지 쓴다(`-k 5`, `--hitk-factor 40`).
   배정은 score가 `--min-score`(0) 이상이고 hit length(read에서 reference와 맞은 길이)가 `--min-hitlen`(25,
   `full-pipeline`과 `classify-reads`의 기본값) 이상일 때 받아들인다. 출력: `02_classify/`
   (`reports/*.cfr.tsv`, `reports.tsv`, `samplesheet.classified.tsv`, `classify_summary.tsv`).
   `classify.min_hitlen: auto`(`--min-hitlen auto`)이고 `--control-summary`가 없으면 `full-pipeline`은
   `control-reads`(`--n-reads 50000`, `02_control_reads/`), 그 read에 대한 `classify-reads`
   (`02_control_classify/`), `control-summary`(`02_control_summary/`, 목표는 chance hit(우연히 생긴 배정) 1 %와
   FDR(거짓 발견 비율) 1 %)도 실행한다. 그 표에서 threshold(기준값)를 가져와 `classify_summary.tsv`를 다시
   쓰고, 같은 threshold를 Stage 3과 4에서 쓴다. `classify-audit`은 `full-pipeline`이 실행하지 않는 별도
   command다.
3. **Stage 3, `run`.** 받아들인 배정이 없는 read를 `unclassified_reads/`에 쓰고, sample을 합쳐서
   assemble(read를 이어 붙여 contig를 만드는 일)한다(`assembler: auto`는 RNA mode에서 rnaSPAdes, DNA mode에서 PenguiN이고,
   DNA pool이 read pair 5천만 개를 넘으면 MEGAHIT). contig(read를 이어 붙여 만든 서열)마다 순서가 정해진 layer 목록(rRNA, organelle, host, virus,
   k-mer database, 진균·원생생물 marker, protein; 먼저 맞은 것이 이긴다)에서 category 하나를 받고, read를 sample별로 다시 맞춘다.
   출력: `03_run/`.
4. **Stage 4.** `contig-bin`(`panel.run_contig_bin: true`일 때만), `panel-build`(`04_panel/`),
   unclassified read(classifier가 배정하지 못한 read)에 대한 `panel-quant --ambiguous em --imputations 10`
   (`04_quant_em/`), `panel-taxonomy`(`04_ptx/`), 그리고 rank(종, 속 같은 분류 단계)마다
   `taxa-table --assign lca`(`04_taxa_<rank>_lca/`)와 `taxa-table --assign em
   --merge-panel`(`04_taxa_<rank>_em/`, 합친 table은 `merged/`).
5. **Stage 5, rank마다.** `taxa-uncertainty`(bootstrap(read를 복원 추출해 다시 계산하는 일) 100번,
   realization 10개), taxa table과 합친 table 각각에 대한 `bleed-floor`, `detection`, `da`(`--struc-zero`를
   준 ANCOM-BC2, imputation(애매한 read를 한 후보에 넣어 만든 정수 table 하나)에 걸쳐 pooling,
   `--p-adjust BH`), `da-robustness`(ANCOM-BC2, ALDEx2, LinDA; `stats.skip_robustness`면 건너뛴다).
   `effective-abundance`는 선택해서 쓰는 별도 command다.
6. **Panel b.** Stage 1은 `raw_reads`, `after_fastp`, `after_rrna`, `after_host`, `clean_reads`를 기록한다. 예시에는
   organelle 단계가 없어서 마지막 둘이 같다. clean pair 가운데
   받아들인 배정이 있는 것은 `taxa-table`이 센다(rank에서 유지, 제외한 lineage에 속함, rank 위에서
   unresolved). 나머지는 `panel-quant`가 한 번씩 센다(panel feature(panel에서 한 생물로 세는 단위),
   decoy(대상이 아닌 read를 받아 내는 서열), unmapped). `merged/reconciliation.tsv`는 두 쪽을 더한 값이
   sample의 입력 read 수와 같은지 확인한다.

## 코드 위치

- `src/unclassified_meta/full_pipeline.py`: `STAGES`, `DEFAULT_FULL_CONFIG`, `_run_stage1_preprocess`부터
  `_run_stage5_stats`까지, `run_full_pipeline` (폴더 이름과 각 command에 넘기는 옵션)
- `src/unclassified_meta/preprocess.py`: `preprocess_samples`
- `src/unclassified_meta/classify_reads.py`; `src/unclassified_meta/extract.py`: `centrifuge_reads` (받아들인
  배정)
- `src/unclassified_meta/assemble.py`: `choose_assembler`; `src/unclassified_meta/classify.py` (layer 순서)
- `src/unclassified_meta/panel.py`: `quantify` (panel 쪽 ledger); `src/unclassified_meta/taxa.py`: `LEDGER_COLS`,
  `merge_with_panel` (reconciliation)
- README 12절

## 한계

- panel b의 수는 예시로 지어낸 값이다(`input/partition.tsv`). 실제 sample의 값이 아니다.
- 폴더 이름은 rank S의 것만 보였다. `panel.ranks`의 기본값은 G와 S이고, rank별 폴더는 둘 모두에 대해 생긴다.
- stage 사이의 주된 전달만 그렸다. `taxa-table`은 Stage 2의 report도 읽고, `panel-quant`는
  `03_run/unclassified_reads/`를 읽는다.
- `--ambiguous ledger`(`full-pipeline` 밖에서 `panel-quant`의 기본값)에서는 panel 쪽에 애매한
  fragment(read pair 하나 또는 single read 하나)를 적는 ledger 열이 두 개 더 있다. 그것은 그리지 않았다.
- seal 파일은 `MANIFEST.json`이다. 다만 `04_panel/`과 `04_quant_em/`에서는 `provenance.json`이다(slide 2).
