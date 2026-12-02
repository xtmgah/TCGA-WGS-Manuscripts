# December figure validation

The reference is the five-page December manuscript supplied as `main_figures (1).pdf`. Its SHA-256 digest is `0d0d16e5db7ec4f9d63f80e81bc2d7af09d5066862ed4bb8e9bfb84e39c69911`. It matches the manuscript project copy byte for byte. The [reference PDF](../reference/main_figures.pdf), [captions](../reference/main_figure_captions.txt) and [source index](../reference/panel_source_index.tsv) identify the edition.

## Visual checks

Both builds produce five individual PDFs, previews and a combined PDF. Verification compares the data redraw with the reference page by page, checks the titles and 46 panel letters against the index, and checks the combined pages against the individual data redraws. The HTML reports embed both versions of each figure.

The table gives the percentage of page pixels differing between the **independent assembly of editable publication components** and the reference. A pixel is counted if any RGB channel differs by more than 16 on a 0–255 scale. Both pages are rasterized at their native positions. The mask includes whitespace. A separate comparison measures changes inside each panel frame. These percentages apply specifically to the manuscript-layout output.

| Figure | Lettered panels | At 150 dpi | At 300 dpi |
| --- | --- | ---: | ---: |
| 1 | a–g | 0.299% | 0.266% |
| 2 | a–h | 0.079% | 0.078% |
| 3 | a–k | 0.046% | 0.048% |
| 4 | a–e | 0.092% | 0.093% |
| 5 | a–o | 0.066% | 0.067% |

The largest 150-dpi panel-frame difference is 0.411% in Figure 1a. Small text-position and rasterization differences remain. The data redraw uses its own typography, colors and spacing, so its visual check uses side-by-side pages and [150-dpi redraw fingerprints](../tests/reviewed_redraw.json) from the tested environment. The build writes per-panel metrics in `outputs/run_manifest.json`, side-by-side images and difference masks in `outputs/verification/`. The [reviewed fingerprints](../tests/reviewed_editorial.json) cover all five manuscript-layout pages at both resolutions with the pinned renderer.

## Numerical checks

The R build passed 28 comparison groups covering 300 values. The Python checks also passed all 28 cross-event ordering comparisons, gain-timing resampling and ecDNA count checks. Figure 3 reconstructs the CIC regional copy-number track using segment data and the CIC locus, including 63 ASTRO-1 regional LOH cases. The ecDNA cohort in Figures 5i–j contains 97, 85 and 44 primary tumors across GBM-1/2/3, and the matched RNA analyses use 85, 67 and 59. The [methods](STATISTICAL_RECOMPUTATION.md) distinguish refitted statistics from saved upstream results.

## Repeat the check

From the project directory with the matching author-request bundle installed, run the following commands.

```sh
Rscript Rscripts/reproduce.R --figures 1-5 --verify --render-reports
python tests/check_release.py
```

On December 2, 2026, the public archive was extracted into an empty directory. Its 36 public inputs passed verification before the private bundle was installed. The complete build produced the same run manifest, ten byte-identical PNG previews and six byte-identical HTML reports as the working copy. The public archive contained exactly the 95 tracked project files. The private archive contained 20 numeric tables and 103 publication components.

An independent author-side export from the three pinned source archives regenerated the same 56-file manifest and verified all component digests. The single-figure R entry point also reproduced Figure 3 and its HTML report from the numeric tables with the editorial component path absent. Software versions and the platform tested are recorded in the [environment notes](ENVIRONMENT_VALIDATION.md).
