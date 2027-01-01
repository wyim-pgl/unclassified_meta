# Joint EM: 한 taxon의 classifier read와 panel read를 한 번에 맞추기

**그림 설명.** (a) 봉인된 두 class table에서 온 한 sample의 read class다. classifier(read를 분류군에 배정하는
프로그램) 쪽(`taxa-table --per-read --assign em`)과 panel(정량 대상 서열과 decoy를 모은 reference) 쪽
(`panel-quant --ambiguous em`)이 있고, 각 class가 joint fit(양쪽 class를 합쳐 한 번에 하는 EM 계산)에서 어떤 class가
되는지 적었다. `--panel-taxonomy`가 P1과 P2를 taxa(분류군) A와 B에 놓았다. P3은 taxID(NCBI 분류군 번호)가 없다.
decoy(대상이 아닌 read를 받아 내는 서열)는 후보로 남는다. (b) taxon A를 세는 두 방법이다. `posthoc`은 양쪽을
따로 맞춘 뒤 행을 더하고(16 + 4 = 20), `joint-em`은 후보가 같은 class를 합쳐 한 번 맞춘다
(9 + 22 x 0.643 = 23.14). (c) 두 mode의 merge된 count와 그 막대 그림(P3은 두 mode에서 같다), 그리고 `collapsed.tsv`에 적히는 feature별
panel read 수다.

## 단계

1. 코드가 확인하는 전제 조건: taxa table은 `--per-read --assign em`으로 만들었고, panel은 unclassified
   read(classifier가 배정하지 못한 read)에서 `panel-quant --ambiguous em`으로 셌으며(`reads_scope` =
   `unclassified`), 둘 다 같은 EM(여러 후보에 맞는 read를 추정 비율로 나누는 반복 계산) engine(EM을 계산하는
   구현(Python 또는 Rust))을 썼다. 아니면 `--merge-mode joint-em`은 거부된다. 기본값은 `--merge-mode posthoc`이다.
2. panel 후보를 모두 taxa의 token(EM에서 후보 하나를 가리키는 이름) 공간으로 옮긴다. collapse plan에서 상태가
   `collapsed`인 feature(panel에서 한 생물로 세는 단위)는 rank(종, 속 같은 분류 단계)에서의 제 taxon이 된다
   (P1 -> A, P2 -> B). 그 밖의 feature는 `#panel|<feature>`가 된다. decoy는 `#panel_decoy|<decoy>`가 된다.
   맞는 자리가 없는 fragment(read pair 하나 또는 single read 하나)는 fit에 들어가지 않는다. classifier 쪽 token
   (`#dropped|`, `#unresolved|`, `#not_in_taxonomy|`)은 그대로 둔다.
3. 옮긴 뒤 후보가 같은 class를 양쪽에 걸쳐 합친다({A}: 8 + 1, {B}: 2 + 3, {A, B}: 10 + 12).
4. 합친 class에 EM 하나(`em.expected_counts`)를 맞춘다. 여기서는 A : B = 9 : 5이므로 A가 공유 read 22개 가운데
   0.643을 가져간다.
5. token을 행으로 바꾼다. taxa와 `#panel|` feature는 쓰인다. decoy와 classifier 쪽 `#` token은 read를 두고
   경쟁하지만 행을 받지 않는다.
6. `--imputations M`이 있으면 정수 table M개를 joint fit에서 뽑는다(자체 난수 흐름). 양쪽의 것을 가져오지 않는다.
7. `reconciliation.tsv`는 joint 비율에서 쪽마다 E-step을 한 번 해서 채운다. 그래서 classified + panel read의 합은
   여전히 sample의 read 수와 같다(여기서는 20 + 25).
8. `--panel-taxonomy`가 있으면 `collapsed.tsv`에는 모든 panel feature와, joint 비율로 나눈 그 feature의 panel read
   수가 적힌다. panel class 하나를 그 token들에 joint 비율로 나누고, 한 token을 함께 쓰는 feature끼리는
   `panel-quant` count로 나눈다(P1 = 1 + 12 x 0.643 = 8.71, P2 = 3 + 12 x 0.357 = 7.29, P3 = 4). `posthoc`에서는
   이 파일에 `panel-quant` count가 들어간다(P1 4, P2 12, P3 4).

## 코드 위치

- `src/unclassified_meta/joint_em.py`: `panel_token_map`, `project_panel_candidate`, `build_joint_classes`,
  `fit_joint_sample`, `target_feature_id`, `joint_unique_counts`
- `src/unclassified_meta/taxa.py`: `merge_with_panel` (`is_joint` 갈래), `collapse_plan`, `_parse_taxa_class_df`,
  `_parse_panel_class_df`
- `src/unclassified_meta/cli.py`: `--merge-mode` (선택지 `posthoc`, `joint-em`)
- README: "Read partition, Joint Equivalence-Class EM (`--merge-mode joint-em`), and abundance branches"

## 한계

- joint fit은 혼합 모형 하나다. 한 taxon은 classified read와 panel read에 대해 비율 하나를 가진다. panel read는
  classifier가 놓지 못한 read이므로 이것은 가정이다. slide는 이 가정을 적어 두었고, 어느 mode가 참값에 더 가까운지는
  말하지 않는다.
- 한쪽의 class만 가진 후보 group(P3)에서는 두 mode의 count가 같다. collapse된 feature가 없을 때도 같다
  (`--panel-taxonomy`가 없으면 공유되는 token이 없다). 공유 class가 양쪽에 read가 있는 후보와 만나는 곳에서 두 mode가
  달라진다.
- 예제의 fit은 단순한 EM 반복이다. 숫자(posthoc A 20, B 16; joint A 23.142857, B 12.857143, P3 4)는 이 worktree의
  `em.expected_counts`, `joint_em.fit_joint_sample`과 맞춰 확인했다. `collapsed.tsv` 값은 코드에서 읽은
  `merge_with_panel`을 따랐다. merge 자체를 봉인된 폴더로 돌려 보지는 않았다.
- Python engine은 모든 class의 read를 조건부 이항 추출로 뽑는다(`em._draw_assignments`). read가 16개 이하인 class를
  하나씩 뽑는 것은 native helper(Python이 불러 쓰는 별도 실행 파일)뿐이다. 그래서 같은 `--seed`라도 그 변경 전과는
  다른 imputation(애매한 read를 한 후보에 넣어 만든 정수 table 하나) table이 나온다. 분포는 같다.
- 그리지 않은 것: imputation 추출, merge된 행의
  `unique_counts.tsv`, 상태가 `above_rank`, `dropped_lineage`, `not_in_taxonomy`인 feature(`#panel|` token으로
  남는다), `--engine` 확인.
