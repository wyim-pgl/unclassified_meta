# Reference 받기

[English](../How-to-get-references.md) · [도구별 역할](Tools.md) · [입력 준비](How-to-prepare-input.md)

## 자동 다운로드

**내 시료에 쓸 reference(비교 기준 서열)는 `download-refs`로 한 번 준비한다.** 기본 자료를 내려받고 검색용 index(색인)를 만든 뒤 버전을 기록한다. `run`과 `full-pipeline`은 준비된 파일을 읽는다. 빠진 DB를 실행 중에 자동으로 받지는 않는다. [시료 3개 예제](Quick-start.md)는 작은 reference를 직접 만든다.

1. **용량을 먼저 확인한다.** 이 단계는 선택 사항이다. 서버에 접속해 목록과 크기를 확인하지만 서열은 받지 않는다. `?`는 서버가 크기를 알려 주지 않았다는 뜻이다.

```bash
unclassified-meta download-refs --outdir refs --dry-run
```

2. **내려받고 index를 만든다.** 8은 사용할 thread(동시 작업 단위) 수다. [기존 측정](#주소와-크기)에서 기본 묶음은 작업 중 최대 약 1.8 GB를 썼다. 중단되면 같은 폴더로 다시 실행한다.

```bash
unclassified-meta download-refs --outdir refs --threads 8
cat refs/REFS_VERSION.tsv
```

3. **분석에 연결한다.** `run`에는 `--refs refs`를 준다. `full-pipeline`은 YAML 설정의 `assemble.references.refs_dir`에 `refs` 경로를 적는다. [실행 예제](How-to-run-and-choose-options.md#기본-명령)의 숙주 이름과 파일 경로는 내 자료로 바꾼다. 계산 노드에 인터넷이 없으면 인터넷이 되는 컴퓨터에서 내려받고 검증 파일을 포함한 폴더 전체를 옮긴다.

### 무엇까지 자동으로 받을까?

- **RefSeq 바이러스 유전체와 단백질** · 기본 `viral/`<br>
  BLASTN과 DIAMOND로 조립 서열을 검사한다.

- **SILVA와 Rfam의 rRNA** · 기본 `rrna/`<br>
  RNA 전처리와 조립 서열 검사에서 시료 유형에 맞는 묶음을 쓴다.

- **Swiss-Prot 식물 단백질** · 기본 `protein/`<br>
  DIAMOND로 식물 단백질과의 유사성을 본다.

- **사람 유전체 또는 세포소기관** · 선택 시 `--only human` 또는 `--only organelle`<br>
  아래의 숙주·세포소기관 검사에 쓴다.

- **분석 대상 숙주 유전체** · FASTA를 따로 준비<br>
  1단계는 `preprocess.host_index`, 3단계는 `--host` 또는 `assemble.references.host`로 지정한다.

- **Centrifuger 또는 Kraken2 분류 DB** · 따로 준비<br>
  2단계에는 Centrifuger index와 같은 버전의 분류 체계 파일이 필요하다. 조립 서열의 추가 분류는 선택 사항이다.

숙주가 없는 `environment` 시료는 숙주를 생략할 수 있다. 단독 `run`에서 contig(조립 서열) 분류용 Centrifuger 또는 Kraken2 index가 작동하면 기본 세 묶음을 생략할 수도 있다. 분류기 DB와 `refs/` 안의 BLAST·DIAMOND index는 용도가 다르다.

### 완료 확인

`refs/download-refs.log`와 `refs/REFS_VERSION.tsv`를 확인한다. 기본 하위 폴더마다 `MANIFEST.json`이 있어야 한다. SILVA에서 공개한 검증값을 받지 못하면 멈추므로 먼저 연결을 확인하고 재시도한다. `--allow-unverified-silva`를 직접 지정하면 검증하지 못했다는 기록이 남는다.

기본 결과는 다음과 같다.

```
refs/
  viral/refseq_viral.fna            RefSeq viral genomes, with BLAST index
  viral/refseq_viral_protein.dmnd   RefSeq viral proteins, DIAMOND database
  rrna/plant_rrna.fasta             plant rRNA, with BLAST index
  rrna/metazoa_rrna.fasta           animal rRNA (used by --domain human / animal)
  rrna/eukaryote_rrna.fasta         plant + animal rRNA (used by --domain environment)
  protein/sprot_viridiplantae.dmnd  Swiss-Prot plant proteins, DIAMOND database
  REFS_VERSION.tsv                  what was downloaded, from where, when, sizes, sequence counts
```

## 주소와 크기

크기는 2026-11-17에 RefSeq release 238로 잰 값이다. RefSeq viral은 release마다 커지므로 숫자가 조금 더 클 수 있다.

* [RefSeq viral genome](https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/)<br>
  `viral.*.1.genomic.fna.gz` · 178 MB · 709 MB (genome 19,641개, BLAST index 포함)
* RefSeq viral 단백질<br>
  `viral.*.protein.faa.gz` · 107 MB · 447 MB (단백질 722,823개, DIAMOND database 포함)
* [SILVA 138.2 SSU](https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/)<br>
  `SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz` · 201 MB · rRNA 전체: 71 MB (서열 37,663개)
* SILVA 138.2 LSU<br>
  `SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz` · 71 MB · rRNA 전체에 포함
* [Rfam 5.8S rRNA](https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/fasta_files/RF00002.fa.gz)<br>
  `RF00002.fa.gz` · 0.8 MB · rRNA 전체에 포함
* Swiss-Prot Viridiplantae · [UniProt REST query](https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=%28reviewed%3Atrue%29%20AND%20%28taxonomy_id%3A33090%29)<br>
  stream으로 받는 FASTA (단백질 42,110개) · 10 MB · 41 MB

**합계: 내려받기 약 0.53 GB, 디스크에서 1.3 GB.** 내려받은 `.gz` 파일이 아직 남아 있는 동안에는 최대 약 1.8 GB를 쓴다. `--keep-sources`를 붙이지 않으면 이 파일들은 준비가 끝난 뒤 지워진다. 우리 cluster에서는 명령 전체가 2분 걸렸고 메모리는 0.3 GB를 썼다. 연결이 느리면 5-20분을 잡는다.

식물 rRNA 묶음에는 녹색식물(핵 18S와 28S), 색소체, 미토콘드리아의 SILVA record와 Rfam 5.8S 서열 전부가 들어 있다. 동물 묶음(`metazoa_rrna.fasta`)에는 동물과 미토콘드리아가, 진핵생물 묶음에는 둘 다 들어 있다. `--domain`이 묶음을 고른다: `plant`는 식물, `human`과 `animal`은 동물, `environment`는 진핵생물. 세 묶음 모두 세균과 균류의 rRNA는 일부러 뺐다. 그래야 그런 contig(read를 이어 붙여 만든 서열)가 뒤의 검사로 넘어간다.

## 선택 사항: host로 쓰는 사람 genome

사람 sample을 다루거나 사람 read를 decoy(대상이 아닌 read를 받아 내는 서열)로 받아 내려면, `download-refs`로 T2T-CHM13v2.0 genome을 내려받거나 이미 가진 사람 genome FASTA를 넣는다. 어느 쪽이든 파일은 `refs/human/human_t2t_chm13v2.fna`가 된다.

```console
unclassified-meta download-refs --outdir refs --only human
unclassified-meta download-refs --outdir refs --only human --human-fasta /path/human_genome.fa
```

## 선택 사항: organelle genome

`download-refs --only organelle --taxonomy tax/`는 RefSeq mitochondrion·plastid release를 받거나, `--organelle-fasta`로 준 파일을 lineage(계통)에 따라 나눈다(`tax/`에는 `nodes.dmp`와 `names.dmp`가 있어야 한다):

```
refs/organelle/
  host_dietary_organelle.fna        animal and plant organelles (host or food)
  viridiplantae_organelle.fna       plant organelles (used by --domain plant)
  metazoa_mitochondrion.fna         animal mitochondria
  human_mitochondrion.fna           human mitochondrion
  microbial_organelle_ox.fna        fungal and protist organelles, headers tagged OX=<taxid>
  models/<species>_organelle.fna    one file per model species
```

진균·원생생물 organelle은 host organelle과 따로 둔다. 그래서 여기에 맞는 contig는 host로 지워지지 않고 `fungi`나 `protozoa`가 된다(`--microbial-organelle`). `--organelle-species`는 아래 key를 받는다(쉼표로 잇거나 여러 번 준다): `human`, `mouse`, `rat`, `macaque`, `pig`, `cattle`, `sheep`, `dog`, `chicken`, `xenopus`, `zebrafish`, `drosophila`, `celegans`, `honeybee`, `mosquito`, `arabidopsis`, `rice`, `maize`, `wheat`, `tomato`, `tobacco`, `soybean`, `medicago`, `poplar`, `physcomitrium`, `chlamydomonas`, `yeast`, `fission_yeast`, `neurospora`, `aspergillus_nidulans`, `candida`, `dictyostelium`. `homo_sapiens` 같은 학명도 된다.

## 선택 사항: contig용 Kraken2 database 또는 Centrifuger index

`--kraken2-db DIR`을 주면 rRNA, host, virus가 아닌 contig를 Kraken2로도 분류한다. 그러면 세균, 균류, 사람 같은 category가 더해진다. `--centrifuger-db PREFIX`(반복해서 줄 수 있다. index의 `nodes.dmp`와 `names.dmp`가 든 폴더를 `--centrifuger-taxonomy DIR`로 함께 준다)는 같은 일을 Centrifuger index로 하며, Kraken2보다 먼저 검사한다. 미리 만든 database는 <https://benlangmead.github.io/aws-indexes/k2>에 있다. 10/22/2026 release의 크기(archive / index)는 다음과 같다.

| Database | Archive | Index |
|---|---|---|
| Viral | 0.5 GB | 0.6 GB |
| Standard-8 | 5.5 GB | 7.5 GB |
| Standard | 84.6 GB | 109.4 GB |
| PlusPF | 89.7 GB | 116.1 GB |

Kraken2는 index를 메모리에 올리므로, job에는 적어도 index 크기만큼의 RAM이 있어야 한다.

## 손으로 내려받기

인터넷이 없는 서버에서는 다른 컴퓨터에서 준비한 `refs/` 전체를 복사하는 방법이 가장 간단하다. `MANIFEST.json`이 온전하면 다시 등록할 필요가 없다. 직접 모은 파일에 검증 기록이 없다면 기본 경로와 파일명을 맞춘 뒤 `seal-refs`로 등록한다. 이 명령은 FASTA를 확인하고 필요한 BLAST·DIAMOND DB와 검증 파일을 만든다. 원본을 바꿨다면 변경 사항과 출처를 확인한 후 다시 등록한다.

```console
unclassified-meta seal-refs refs --version refseq_viral_genomic=RELEASE --version refseq_viral_protein=RELEASE \
    --version plant_rrna=SILVA_138.2
```

`RELEASE` 자리에는 RefSeq release 폴더의 `RELEASE_NUMBER` 파일에 적힌 번호를 넣는다. 폴더의 파일을 하나라도 바꾸면 `seal-refs`를 다시 실행한다.

## 이미 가진 reference 다시 쓰기

* 이미 만들어 둔 식물 rRNA FASTA: `unclassified-meta download-refs --outdir refs --rrna-fasta /path/plant_rrna.fasta`
* 일부 묶음만: `--only viral`, `--only rrna`, `--only protein`, `--only human`, 또는 이 가운데 여럿(`--only viral rrna`). `--only`를 주지 않으면 기본 세 묶음을 내려받는다.
* 파일 하나하나를 `--refs` 대신 `run`에 바로 줄 수도 있다: `--rrna`, `--virus`, `--virus-protein`, `--protein`. FASTA와 DIAMOND `.dmnd` 파일을 받고, 없는 BLAST index는 자동으로 만든다.
* 자기 reference도 같은 방식으로 `run`에 준다: `--organelle`, `--extra-virus-fasta`, `--viroid`, `--host-proteome`. [실행과 옵션 선택](How-to-run-and-choose-options.md#run의-모든-옵션)을 본다.

꼭 필요한 reference나 host genome이 없으면 `run`은 시작하자마자 `ERROR: missing references:`와 빠진 것의 목록, 그리고 `download-refs`를 먼저 실행하라는 안내를 내고 멈춘다.

다음: [입력 준비하기](How-to-prepare-input.md).
