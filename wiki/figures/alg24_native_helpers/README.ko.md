# 선택 사항인 Rust helper와 Python이 이를 부르는 방법

**그림 설명.** (a) `native.find(tool)`: 먼저 스위치 `UNCLASSIFIED_META_NATIVE`를 보고, 이어서 세 곳을 정해진
순서로 찾는다. 경로가 나오면 helper(Python이 불러 쓰는 별도 실행 파일)가 돌고, `None`이면 Python 코드가 돈다. 그 아래 표는
가상의 컴퓨터 한 대에 있는 tool 세 개에 이 규칙을 적용한 것이다. (b) `native/`에 있는 crate(Rust 패키지 단위) 세 개의
helper 호출 아홉 가지(dark red), 각 호출이 대신하는 Python 함수(navy), pipe로 오가는 내용. (c) helper가 돌려줄 수 있는 모든
신호와 Python 쪽 호출자가 그때 하는 일. `um-paf`의 "defer" 응답도 포함한다. (d) `um-em`은 저절로 쓰이지 않는다.
`--engine native`로 고르는 EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산) engine(EM을 계산하는 구현(Python 또는
Rust))이며, manifest(파일별 sha256을 적은 봉인 기록)에 기록된다.

## 단계

1. `native.find(tool)`은 `UNCLASSIFIED_META_NATIVE`가 `0`, `false`, `no`, `off` 중 하나이면 `None`을 돌려준다
   (기본값 `1`). 그렇지 않으면 `$UNCLASSIFIED_META_NATIVE_DIR/<tool>`, checkout 옆의
   `native/target/release/<tool>`, `PATH`의 `<tool>` 가운데 처음 나오는 실행 파일을 돌려준다.
   알려진 tool: `um-em`, `um-fragments`, `um-paf` (`native.TOOLS`).
2. 계산 예 (`input/find_example.tsv`): `um-fragments`는 2번 자리에만 있으므로 `find`가 2번 자리를 돌려준다.
   `um-paf`는 세 곳 모두에 있으므로 1번 자리가 선택된다. `um-em`은 어디에도 없으므로 `find`가 `None`을 돌려준다.
   스위치가 `0`이면 셋 다 `None`이다. script가 이 탐색 순서를 표에 적용한다.
3. Panel b (`input/helpers.tsv`). `um-fragments sam-primary`와 `sam-classes --map FILE`은 Bowtie 2의 출력 pipe를
   표준 입력으로 읽고, count 행과 fragment(read pair 하나 또는 single read 하나) 수를 돌려준다. `sam-classes`는
   서열 -> feature(panel에서 한 생물로 세는 단위) 대응표를 임시 binary 파일로 받는다. `um-fragments kraken2 FILE`과
   `centrifuge [--min-score N] [--min-hitlen N] FILE`은 추출할 read의 ID, 구분 줄,
   `total, classified, low-score, sum h, sum h^2`를 차례로 흘려보낸다(마지막 둘은 모든 read ID의 `io_utils.IdChecksum`). `um-fragments centrifuge-audit [--min-score N] [--min-hitlen N]
   [--fallback-taxid ID]... FILE`은 `classify-audit` command를 위해 sample 하나의 read별 집계를 하고
   (`classify_audit._audit_one_sample`), count 11개를 한 줄로 출력한다: total, unfiltered_any, no_hit,
   classified, named_classified, fallback_only, below_threshold, hl_lt25, hl_25_29, hl_ge30, unclassified.
   `um-fragments control-grid --scores N,.. --hitlens N,.. [--prefix P] [--all-control] FILE`은
   `control-summary`를 위해 Centrifuge(r) 파일 하나의 threshold(기준값) grid를 만든다(`control._file_grids`). 형식 줄
   `um-fragments control-grid 1`에 이어, control read(서열을 뒤집어 만든 대조 read)와 real read 각각 한 줄씩 read 수와
   (hit-length cutoff x score bin) count를 출력한다. `control-summary --threads`는 worker마다 파일 하나를 돌린다.
   `um-paf cover FILE`과 `segments FILE`은 정수 표를 출력하며, 표는
   `#um-paf<TAB>ok<TAB><rows>`로 끝난다. `um-em fit | impute | resample`은 표준 입력으로 작업 text(`um-em 1`, `params`,
   `key`, `draws`, `block`..., `end`)를 읽고 `point` / `boot` / `real` 기록과 `end`를 출력한다.
4. `um-fragments`와 `um-paf`는 찾아지면 항상 쓰인다. 결과는 Python 결과와 같아야 한다
   (값, 순서, 오류 종류와 메시지). `um-fragments`는 아무도 읽지 않은 `run_bowtie2`의 Bowtie 2 stream일 때,
   text가 strict UTF-8로 해석될 때, 그리고 Centrifuge threshold가 평범한 64-bit 정수일 때만 쓰인다.
   `centrifuge-audit`는 같은 두 조건(strict UTF-8, 평범한 64-bit 정수 threshold)에서 쓰이며, Bloom filter(중복 후보를
   빠르게 걸러 내는 bit 배열) 크기가 기본값이고 fallback taxID(NCBI 분류군 번호)가 앞뒤 공백 없는 비어 있지 않은
   text일 때만 쓰인다. `control-grid`는 Centrifuge(r) 파일(Kraken2 제외)에, `--max-real-reads-per-file` 없이,
   strict UTF-8 text이고 grid 값이 64-bit일 때 쓰인다.
   `um-paf`는 정수만 돌려주고, Python이
   `round(100 * matches / block, 2)`와 `covered / qlen`을 계산한다.
5. Panel c (`input/outcomes.tsv`). `um-fragments`: exit 3이고 stderr 마지막 줄이
   `UMERR<TAB>kind<TAB>hex text`이면 Python parser 자신의 예외가 된다(`ValueError`, `KeyError`, 또는
   `int(text)`, `int(float(text))`, `normalise_read_id(text)`의 예외). 0이 아닌 그 밖의 exit는
   `StepError`이다 (`native.raise_helper_error`). `centrifuge-audit`에서는 kind `centrifuge-audit-columns`와
   `centrifuge-blocks`가 Python audit의 `ValueError`가 되고(열이 6개 미만인 경우, read 하나가 떨어진 block에
   나뉘어 나온 경우), field가 11개가 아닌 응답은 `StepError`이다. `control-grid`에서는 kind
   `control-columns`와 `centrifuge-blocks`가 Python 코드의 `ValueError`가 된다. exit 2(이 subcommand가 없는
   build)와 다른 형식 줄은 다시 build하라고 알리는 `StepError`이다. count가 맞지 않는
   `kraken2` / `centrifuge` 응답도 `StepError`이다. `um-paf`: `#um-paf<TAB>defer<TAB><reason>`은 파일을 되돌려 주는 신호이고,
   Python parser가 그 파일을 읽는다. exit 65는 helper의 메시지를 담은 `ValueError`이다. 다른 exit이거나
   닫는 줄이 없으면 `StepError`이다 (`classify.run_um_paf`). `um-em`: exit가 0이 아니거나 출력이 불완전하면
   `RuntimeError`이다 (`em.native_job`). 어떤 실패도 Python으로 되돌아가지 않는다.
6. Panel d. `--engine python`이 기본값이며 helper를 시작하지 않는다. `--engine native`는 `um-em`을 찾지 못하면
   어떤 작업도 하기 전에 실패한다. engine은 worker process를 위해 `UNCLASSIFIED_META_EM_ENGINE`에 보관된다.
   manifest에는 `"engine": "native"`와 `"engine_native": {helper, helper_sha256, generator, seed_derivation,
   sampling, tolerance}`가 기록된다 (`em.engine_record`). `em.require_engine_of`는 `taxa-uncertainty`와
   `taxa-table --merge-panel --merge-mode joint-em`에서 다른 engine이 만든 EM table을 거부한다.

## 코드 위치

- `src/unclassified_meta/native.py`: `find`, `enabled`, `version`, `utf8_strict`, `raise_helper_error`
- `src/unclassified_meta/fragments.py`: `_helper_for`, `_helper_rows`, `native_count_primary`,
  `native_count_classes`, `count_primary`, `count_classes`, `count_features`, `run_bowtie2`
- `src/unclassified_meta/extract.py`: `_native_parse`, `_fits_helper`, `parse_kraken2`, `parse_centrifuge`
- `src/unclassified_meta/classify_audit.py`: `_native_audit`, `_audit_one_sample` (`extract._fits_helper`를 씀)
- `src/unclassified_meta/control.py`: `_native_grids`, `_file_grids`, `NATIVE_GRID_FORMAT`
- `src/unclassified_meta/classify.py`: `run_um_paf`, `parse_paf_cover`, `parse_paf_cover_python`
- `src/unclassified_meta/strains.py`: `read_paf`, `parse_paf`, `parse_cs`
- `src/unclassified_meta/em.py`: `engine`, `set_engine`, `native_binary`, `native_job`, `engine_record`,
  `require_engine_of`, `add_engine_argument`
- `native/um-fragments/README.md`, `native/um-paf/README.md`, `native/um-em/README.md`, `native/Cargo.toml`

## 한계

- `native/`에는 crate가 세 개 있다(`um-em`, `um-fragments`, `um-paf`). Centrifuge audit와 control grid는 독립된 crate가 아니라
  `um-fragments`의 subcommand이다(`src/audit.rs`, `src/control.rs`). 떨어진 block에 나온 read를 찾는 2단계 Bloom filter 검사는
  그리지 않았다.
- panel a의 가상 컴퓨터는 지어낸 것이다. 이 slide를 위해 binary를 build하거나 실행하지 않았다.
- 뺀 내용: 작업과 출력의 정확한 형식, `um-fragments`의 exit code 1과 2(I/O 오류와 사용법 오류,
  둘 다 `StepError`), Python은 받아들이는 값을 helper가 거부하는 알려진 경우(`UNCLASSIFIED_META_NATIVE=0`으로
  다시 실행하라는 안내가 붙은 `StepError`), `UNCLASSIFIED_META_EM_THREADS`, 실행 시간
  (`alg25_engine_agreement_speed` 참고).
