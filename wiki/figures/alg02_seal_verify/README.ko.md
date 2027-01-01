# 출력 폴더는 마지막에 seal하고, 읽기 전에 확인한다

**그림 설명.** (a) `taxa-table`이 출력 폴더 하나를 다시 쓰는 동안의 네 시점: 앞선 실행이 seal(출력 폴더를
manifest로 봉인하는 일)한 상태, `begin()` 뒤, 파일을 쓴 뒤, `seal()` 뒤. 각 행은 파일 하나와 그 sha256의 앞
글자들이고, 회색 행은 없는 파일이다. 상자 아래의 줄은 그 시점에 consumer(다른 단계의 출력을 읽는 단계)가
폴더를 받아들이는지 알려 준다. (b) `seal()`이 쓰는 manifest(파일별 sha256을 적은 봉인 기록). (c) `verify()`의
확인 항목을 코드 순서대로 적었다. (d) seal된 폴더에 가한 변경 네 가지와 다음 단계가 내는 오류. checksum과
메시지는 script가 예시 파일에서 계산한다.

## 단계

1. command는 무엇이든 쓰기 전에 `refuse_overlap(outputs, inputs)`를 부른다. 출력이 입력 파일이면 멈춘다. 같은
   경로, symbolic link, hard link 어느 쪽으로 같아도 마찬가지다.
2. `previous_artifacts(folder)`는 예전 manifest에서 `{file: sha256}`을 읽는다. 앞선 실행의 파일을 나중에
   알아보기 위해서다.
3. `begin(folder, producer)`는 marker(이 프로그램이 쓰는 폴더임을 알리는 표시 파일)
   `.unclassified_meta_generation`을 쓰고(producer 이름이 들어 있다) 그다음 예전 manifest를 지운다. 이때부터
   폴더에는 marker만 있고 seal이 없으며, 어떤 consumer도 읽지 않는다.
4. `remove_stale(folder, previous, keep)`는 앞선 실행이 seal했지만 이번 실행이 쓰지 않는 파일을 지운다(여기서는
   `unique_counts.tsv`). 파일 이름이 `STALE_NAME`에 맞고, 폴더 안의 일반 파일이며, link를 거쳐 닿는 것이
   아니고, sha256이 seal된 값 그대로일 때만 지운다.
5. 각 파일은 `staged(path)`로 쓴다. 같은 폴더에 이름이 겹치지 않는 `.<name>.<random>.part` 파일을 만들고
   `os.replace`로 제자리에 놓는다. 오류가 나면 임시 파일만 지운다.
6. `seal(folder, files, record)`는 manifest를 마지막에, 역시 `staged`로 쓴다. 내용은 단계 기록, 시각
   (`sealed`), 그리고 나열한 모든 파일의 sha256인 `artifacts`다. 파일 없이 부르면 `ManifestError`가 난다.
7. consumer는 `verify(folder, required=...)`를 부른다. manifest가 없거나, 읽을 수 있는 JSON이 아니거나,
   artifact를 하나도 적지 않았거나, 필요한 파일을 적지 않았거나, 적힌 파일이 없거나 sha256이 다르면 실패한다.
   없는 파일과 바뀐 파일은 같은 메시지("changed after they were sealed")를 낸다. 없는 파일은
   `<file>: missing`으로 적힌다(`_changed_label`).
8. `verify_file(path)`는 그 파일 자체가 적혀 있을 것도 요구한다. `verify_consumed(paths)`는 읽을 파일만
   확인하고, marker는 있는데 manifest가 없는 폴더를 거부하며, 이 프로그램이 쓰지 않은 폴더는 확인하지 않는다.

## 코드 위치

- `src/unclassified_meta/manifest.py`: `MARKER`, `begin`, `invalidate`, `previous_artifacts`, `STALE_NAME`,
  `remove_stale`, `seal`, `verify`, `_changed_label`, `resolve_artifact`, `verify_file`, `verify_consumed`, `sealed_bytes`, `private_copies`
- `src/unclassified_meta/io_utils.py`: `staged`, `refuse_overlap`, `same_file`, `preflight`, `folder_lock`
- `src/unclassified_meta/taxa.py`: `_write_table` (`previous_artifacts`, `begin`, `remove_stale`, staged
  쓰기, `seal`: slide가 따르는 순서), `merge_with_panel` (panel d의 consumer, `what="taxa tables"`)
- `src/unclassified_meta/panel.py`: `build_panel` (`provenance.json`을 마지막에 쓴다), `verify_panel`,
  `write_quant_provenance`, `verify_quant`

## 한계

- 파일 네 개는 짧은 예시다(`input/files.tsv`). 실제 `taxa-table --assign em` 폴더에는
  `equivalence_classes.tsv`와 `imputations/`도 있다. 폴더는 script가 메모리 안에서 흉내 낸다. 같은 파일을
  disk에 쓰고 실제 `manifest` module로 한 번 돌렸는데, checksum과 메시지 네 개가 똑같았다.
- `remove_stale`의 순서는 command마다 다르다. `taxa-table`은 `begin` 바로 뒤에, `preprocess`와
  `classify-reads`는 `seal` 바로 앞에 부른다.
- `panel-quant`는 `manifest.seal(..., name="provenance.json")`으로 seal한다. `panel-build`는
  `provenance.json`을 직접 쓴다(`staged`로, 마지막에). 그 뒤 `verify_panel`이 없는 파일과 바뀐 파일을 같은
  방식으로 확인하지만, 자체 문구로 `StepError`를 낸다.
- 그리지 않은 것: `private_copies`(consumer가 입력을 복사하고 그 복사본을 확인한다), `sealed_bytes`(consumer가
  seal된 파일을 한 번 읽고 그 byte를 manifest 기록과 대조한다), `folder_lock`,
  `preflight`(출력 폴더 안에 link가 없어야 한다), 1 MiB 이상인 파일의 sha256 cache.
- manifest의 시각은 예시 값이다.
