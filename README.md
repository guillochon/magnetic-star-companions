# Weighing the companions of magnetic stars with rotation timing

Manuscript, analysis code and timing data for a paper on the companions of magnetic chemically peculiar (Ap/Bp) stars.
A Gaia DR4 orbit usually allows a faint, light companion or a bright, heavy one. The rotation of the magnetic star, timed with TESS, gives the motion of the star itself and separates the two.

| Path | Contents |
|---|---|
| `paper/` | The manuscript (`main.tex`), the compiled PDFs, the bibliography, the tables and one script per figure |
| `analysis/` | Test plans, scripts, input tables, timing of every star and results; start with `analysis/README.md` |
| `analysis/PREREGISTRATION.md` | The plan of the first test, written before its timing was computed. The plans of the later tests are the `PLAN.md` files |
| `analysis/pilot/` | The exploratory pass that came before the test plan |

The timing files are enough to redo the tests and the companion masses. The binned TESS light curves (82 MB) are not included; `analysis/scripts/ingest.py` and `patch.py` rebuild them from public data.
The public copy of `analysis/census/` holds only the tables and scripts that select stars for the fourth test and match them to DR4. The rest of that folder is a separate study that this paper does not use.

Build the paper with `python util/build.py`.

## Publishing

The working repository is private. `python util/push_public.py` copies the files listed under `[public]` in `paper.toml` to `guillochon/magnetic-star-companions`.

## License

MIT, see [LICENSE](LICENSE). The Gaia and TESS data keep the terms of their own sources.
