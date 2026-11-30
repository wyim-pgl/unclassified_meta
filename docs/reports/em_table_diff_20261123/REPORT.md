# 새 EM 표와 이전 EM 표의 차이 (OSD18, 2026-11-23)

질문(ISSUE 3b): `ace3467` 코드로 만든 EM 기대값 표(`taxa_{S,G}_em_v2`)가 round-10 코드 표(`taxa_{S,G}_em`)와
칸당 최대 1.65 리드 다르고 행 수도 다르다(RNA 종 31,881 vs 31,942). 원인은 무엇인가?

## 결론
1. **차이는 EM 정지 규칙(stopping rule) 변경 하나에서 온다.** 이전 코드는 그룹마다 log-likelihood가 최대값의
   0.5 nat 안이라고 인증되면 멈췄다. 새 코드(main `3a3c95e`, docs/BENCHMARK_em.md)는 1e-4 nat 안에서 멈춘다.
   - 이전 Pronghorn 코드 사본 `em_code/`는 `cabe340`에서 round-11 수정이 빠진 판이다. `src/` 전체를 비교하면
     네 파일만 다르다. `em.py`에는 `round_preserving`과 imputation 정수 추출이 없다. `taxa.py`에는
     `dropped_lineages` 기록과 병합 때 그 전달이 없다. `panel.py`에는 panel-quant의 `round_preserving`이 없다.
     `taxa.py`·`panel.py`·`da.py`에는 링크된 imputations 폴더 거부가 없다. taxa-table의 EM fit을 계산하는 코드는 같다.
   - 실제 RNA 종 표는 벤치마크 fit과 같다(`bench_match.py`). 이전 표와 기준판(`e190ef0`)의 차이는 최대
     1.5e-5 리드, 새 표와 최적화판의 차이는 최대 1.2e-3 리드다. 그래서 샘플별 최대 차이(19: 1.6506, 25: 1.4804,
     …, 34: 0.3346)가 18개 샘플 모두 벤치마크와 같다.
   - 두 판의 입력과 옵션은 같다(`stageA.sbatch`, `v2A.sbatch`). 입력(`reports_RNA.tsv` 2026-11-18, Centrifuger
     per-read 파일 2026-11-14)은 두 실행(11-19, 11-20)보다 먼저 만들어졌다.
2. **큰 변화는 이전 fit이 덜 수렴했기 때문이다.** RNA 종 18 샘플에서 0.1 리드 넘게 바뀐 칸 687개(192개
   성분)를 확인했다. 새 EM을 무작위 시작점 5개에서 다시 돌렸다(`ident.py`). 재시작 5회와 새 표 값이 모두
   0.1 리드 안에 드는 칸이 638개다(식별됨, taxon 542개).
   - 0.5 리드 넘게 바뀐 taxon 칸 43개는 모두 식별된다(`start_check.py`). 그중 35개는 고유 리드(unique read)가
     없는 taxon이다.
   - 43개 중 26개는 이전 값이 EM 시작점(지배되지 않는 후보 사이의 균등 분할)과 같다. 이전 fit이 이 칸을 시작점에서
     움직이지 않고 멈췄다. 새 값은 24개가 0.05 리드 미만이고 나머지는 시작점에서 위나 아래로 움직였다. 예: 샘플 19
     taxid 876478은 1.667(시작점과 같음)에서 0.016이 되었다(재시작 0.015-0.028).
3. **49개 칸은 데이터가 정하지 못한다.** 재시작에 따라 0.1 리드 넘게 달라지는 칸이다. 그중 taxon 칸은 34개이고,
   버전 간 변화는 최대 0.325 리드다.
   - 20개(taxon 10쌍)는 정확히 평평한 방향(flat direction)이다. 쌍의 두 taxon은 같은 equivalence class에만
     들어 있다(`pairs.py`). 그런 class의 리드는 2-8개다. 쌍의 합은 정해지지만 둘 사이 분할은 시작점이 정한다.
     두 버전 모두 균등 분할을 낸다.
   - 나머지 29개(taxon 14)는 거의 평평한 방향이다. 재시작 값이 모두 최대값의 1e-4 nat 안에 있는데도 최대
     1.85 리드까지 달라진다. 0.5 리드 넘게 바뀐 칸은 샘플 36의 `#unresolved|133`과 `#unresolved|31993`
     둘뿐이다(1.32 리드 이동). 둘 다 unresolved 토큰이고 taxon 행이 아니다.
4. **log-likelihood:** 192개 성분 중 182개에서 새 fit이 같거나 높다(최대 +0.35 nat). 나머지 10개는 최대
   5.8e-5 nat 낮은데, 1e-4 인증 범위 안이다.
5. **행 수 차이는 imputation 때문이다.** 행 수가 다른 것은 값이 모두 0인 행 때문이다. 이 행은 어느 imputation이
   리드를 뽑았기 때문에 표에 남는다. 이전 표 5,517행, 새 표 5,455행 모두 그렇다(RNA 종). 새 코드는 난수를 다른
   순서로 쓰므로 뽑히는 행 집합이 다르다. 네 표 모두에서 0이 아닌 값을 가진 행은 두 표에 같이 있다.
6. **샘플 합의 차이(최대 0.9 리드)는 ledger 열 사이에서 리드가 옮겨 간 결과다.** EM은 kept taxon과
   `dropped_lineages`·`unresolved_above_rank` 토큰 사이에서 리드를 나눈다. `input_fragments`는 같고,
   `rounding_residual`은 두 표 모두 1e-4 리드 미만이다(최대 7.4e-5).

## 해석과 영향
- 새 표가 최대우도 추정에 더 가깝다. 이전 표와의 차이는 최적화 오차다.
- 같은 class에만 들어 있는 taxon 쌍은 EM 기대값 표에서 시작점이 정한 균등 분할을 받는다. 그런 칸의 기대값은
  쌍의 합으로만 읽는다. MI는 imputation마다 이 분할을 다시 뽑는다. 예: 샘플 36의 taxid 2006109와 2006110은 10개
  imputation에서 4/4, 0/8, 7/0, 3/4, 1/6, 0/8, 5/3, 7/1, 4/4, 7/1 리드를 받았다.
- RNA 종에서 EM 기대값 DA에만 유의한 7개 taxon(Tobamovirus cacti 등, 'v2 실행 결과')은 두 버전 사이에
  0.1 리드 넘게 바뀐 칸이 없다. 이 버전 차이가 그 결과를 바꾸지 않는다.
- 같은 후보 집합을 가진 taxon 쌍은 별도 행으로 남는다. 이를 합칠지는 정하지 않았다(ISSUE 2d와 관련).

## 범위
- 재시작 검사는 RNA 종(18 샘플, 벤치마크 class dump `em_opt/classes`)에서만 했다. 칸별 비교(`emdiff.py`)와 행·ledger
  비교(`rows_ledger.py`)는 RNA·DNA 종·속 네 표 모두에서 했다. 최대 차이는 RNA 종 1.65, RNA 속 1.0, DNA 종 1.65,
  DNA 속 0.5였다.

## 재현 (Pronghorn, `OSD18/szdiag/`)
```bash
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/unclassified_meta/bin/python
$PY emdiff.py          # 칸별 차이, 샘플별 최대, 상위 칸
$PY rows_ledger.py     # 0인 행과 imputation, ledger 열 차이
$PY bench_match.py     # 실제 표 대 벤치마크 fit(em_opt/results)
$PY pairs.py           # 비식별 taxon 쌍의 class 소속
PYTHONPATH=../../em_code_v2/src $PY start_check.py   # 큰 변화 칸의 시작점·고유 리드, rounding_residual, 쌍의 imputation 분할
sbatch ident.sbatch    # 잡 6328726, 1:53:56; 출력 ident_RNA_S.tsv (이 폴더에 사본)
```
`ident_RNA_S.tsv` 열: 성분 크기, MLE support의 incidence rank와 null 차원, 이전/새 값, null-space weight,
재시작 5회의 최소·최대, 성분 log-likelihood 차이(새 − 이전).
