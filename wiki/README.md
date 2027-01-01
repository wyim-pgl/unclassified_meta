# unclassified-meta wiki

[Read the wiki on GitHub](https://github.com/wyim-pgl/unclassified_meta/wiki) · [Browse the same pages here](Home.md) · [한국어](ko/Home.md)

The [quick start](Quick-start.md) generates its own data. The [workflow guide](Run-guide.md) covers all 27 commands. The [benchmarks](Benchmarks.md) link to the plotted counts and measured times.

The [manuscript figures](Paper-figures.md) and [supplementary figures](Supplementary-figures.md) link to the submission PNGs on GitHub Wiki. The commands below rebuild the separate software examples and illustrations.

The [five-stage DAG](Outputs-explained.md#dag) uses the same renderer as the HTML reports. With the package installed, run `python wiki/figures/workflow_dag/draw.py`. The [comparison tables](figures/benchmark/input) separate the six-sample simulation, the four-sample installation check, the Zymo recovery and timing experiments, and the NIBSC standards.

## Redraw the figures

Use Python with pandas, NumPy, Matplotlib and seaborn 0.13. Use Arial or Liberation Sans. Each folder holds its input tables, drawing script, PNG, PDF and SVG. The lab style is optional via `PGL_WIKI`. The built-in palette follows the NPG colors used throughout these examples.

Run from the repository root.

```bash
python -m pip install 'seaborn==0.13.2'
for script in wiki/figures/alg*/*.py
do
  python "$script" || exit 1
done
python docs/make_readme_figures.py
python wiki/figures/benchmark/draw.py
python wiki/figures/build_pages.py
```

The algorithms use their own example inputs. Edit the captions in each figure folder before rebuilding the English and Korean algorithm pages. The example plots use the aggregate counts for the synthetic RNA example and the cactus case with the updated paired-fragment counting rule. The [benchmark inputs](figures/benchmark/input) separate synthetic profiles from the two public mock communities.
