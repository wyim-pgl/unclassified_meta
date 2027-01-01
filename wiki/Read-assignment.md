[Home](Home.md) · [한국어](ko/Read-assignment.md) · [Measured results](Benchmarks.md) · [Group tests](Differential-abundance.md#why-three-methods)

## What happens when a read fits two species?

**LCA and EM decide how to count ambiguous fragments. Posthoc and Joint EM decide when two sources of evidence meet.** Each fragment is one single read or one read pair. Each sample is fitted separately.

### First choose how to count

- **LCA** (lowest common ancestor, `taxa-table --assign lca`) keeps the most specific shared name. If species A and B share a genus, a tie can count at that genus. At species rank it stays unresolved. Look in `ledger.tsv` under `unresolved_above_rank`.
- **Ledger** (`panel-quant --ambiguous ledger`) records a tie between panel features under `ambiguous` without giving either feature the count. This is the standalone panel default. LCA is the standalone taxon default.
- **EM** (expectation-maximization) estimates candidate shares from the sample. It splits each ambiguous count in proportion to the current estimates and recalculates those estimates until they stabilize. A split of 0.8 and 0.2 contributes one fragment in total. A fractional count is an estimate of abundance, not proof of identity.

### Then choose when to combine evidence

The classifier supplies one set of calls. The panel is a collection of assembled sequences against which we map **only the unclassified fragments** for this merge. The two sets of fragments are disjoint. A panel feature and a classifier row can refer to the same species when `panel-taxonomy` supports that link.

**Worked example with 30 fragments.** The classifier has 8 unique to A, 2 unique to B and 10 tied between A and B. The panel contributes 10 different fragments unique to B. Assume A and B share a genus and we ask for species counts.

| Rule | A | B | Unresolved at species rank |
|---|---:|---:|---:|
| LCA plus the 10 unique panel counts | 8 | 12 | 10 |
| Separate EM fits, then add (`posthoc`) | 16 | 14 | 0 |
| One pooled fit (`joint-em`) | 12 | 18 | 0 |

1. **Posthoc** means adding after estimation. On the classifier side, the 8-to-2 evidence splits the 10 ties into 8 and 2. That gives A = 16 and B = 4. Adding the panel gives B = 14. The first split stays fixed.
2. **Joint EM** first combines candidate sets for the same targets. Now the unique evidence is 8 for A and 12 for B. The same 10 ties split into 4 and 6. A = 12 and B = 18.
3. Both totals equal 30. With no shared candidates or no ties to redistribute, the two EM answers can agree. Compare [the real mixtures](Benchmarks.md#public-mock-communities).

### Which setting should I use?

Keep LCA for a conservative taxonomic summary. Use EM to estimate abundance with ambiguous evidence. Keep `--merge-mode posthoc` (the default) to preserve the two fits. Choose `--merge-mode joint-em` when shared targets should inform the allocation on both sides. In `full-pipeline` set `panel.merge_mode` to `joint-em`. Stage 4 also produces an LCA comparison for each selected rank.

Joint EM needs `taxa-table --per-read --assign em`, a panel counted with `--ambiguous em` on `unclassified_reads/`, and `--merge-panel`. Keep the same EM engine and number of imputations on both sides. Supply `--panel-taxonomy` to collapse supported features onto taxon rows. Unlinked sequences retain their feature IDs. Never add a panel counted on **all** reads to the classifier totals.

### Where do the numbers go?

- `unique_counts.tsv` shows fragments with a single candidate. `equivalence_classes.tsv` groups fragments with the same candidates.
- `merged/counts.tsv` holds estimated counts. `merged/collapsed.tsv`, when present, records which features joined named taxa. Check `merged/reconciliation.tsv` for the balance of each sample.
- **Imputation** draws one candidate per ambiguous fragment. `--imputations 20` produces 20 possible whole-count tables from the same samples. These are repeated assignments, not 20 biological replicates. `da` can combine the fits in `mi_results.tsv`.

[Worked commands](Differential-abundance.md#reads-that-fit-several-taxa-em-and-imputations) · [Illustrated example with a different set of counts](Algorithms-3-Panel-and-EM.md)
