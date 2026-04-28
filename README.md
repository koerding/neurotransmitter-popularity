# neurotransmitter-popularity

Bibliometric prevalence analysis for ~35 candidate neurotransmitters
and neuromodulators in the PubMed literature, 2015–2025. Sister project
to [neuro-whitespace](https://github.com/koerding/neuro-whitespace),
which does the same thing for brain regions.

![Neurotransmitter prevalence in PubMed, 2015-2025](prevalence.png)

## Top 30 (PubMed, 2015–2025)

| Rank | Molecule                          |  Papers | Group           |
|-----:|-----------------------------------|--------:|-----------------|
|   1  | dopamine                          |  26,796 | monoamine       |
|   2  | glutamate                         |  24,385 | amino acid      |
|   3  | serotonin                         |  16,402 | monoamine       |
|   4  | GABA                              |  16,342 | amino acid      |
|   5  | acetylcholine                     |   9,570 | cholinergic     |
|   6  | nitric oxide                      |   9,082 | gasotransmitter |
|   7  | norepinephrine                    |   7,165 | monoamine       |
|   8  | adenosine                         |   6,503 | purinergic      |
|   9  | ATP                               |   3,774 | purinergic      |
|  10  | endocannabinoid                   |   3,659 | lipid           |
|  11  | oxytocin                          |   3,337 | neuropeptide    |
|  12  | glycine                           |   2,747 | amino acid      |
|  13  | somatostatin                      |   2,252 | neuropeptide    |
|  14  | orexin                            |   2,148 | neuropeptide    |
|  15  | corticotropin-releasing factor    |   2,066 | neuropeptide    |
|  16  | gonadotropin-releasing hormone    |   1,985 | neuropeptide    |
|  17  | calcitonin gene-related peptide   |   1,979 | neuropeptide    |
|  18  | neuropeptide Y                    |   1,905 | neuropeptide    |
|  19  | histamine                         |   1,827 | monoamine       |
|  20  | vasopressin                       |   1,822 | neuropeptide    |
|  21  | substance P                       |   1,462 | neuropeptide    |
|  22  | epinephrine                       |   1,435 | monoamine       |
|  23  | kisspeptin                        |   1,179 | neuropeptide    |
|  24  | vasoactive intestinal peptide     |   1,124 | neuropeptide    |
|  25  | hydrogen sulfide                  |     942 | gasotransmitter |
|  26  | taurine                           |     939 | amino acid      |
|  27  | carbon monoxide                   |     825 | gasotransmitter |
|  28  | cholecystokinin                   |     820 | neuropeptide    |
|  29  | dynorphin                         |     634 | opioid peptide  |
|  30  | D-serine                          |     580 | amino acid      |

A few observations from the ranking:

- **Dopamine and glutamate** dwarf everything else, each at ~25k papers
  in a decade. They are the only two NTs whose decade volume is near
  hippocampus-size in the brain-regions analysis.
- **Nitric oxide** at #6 is striking — even after restricting to a
  neuroscience scope, NO is more popular than norepinephrine,
  acetylcholine-aside. The classical "small molecule NT" club is
  smaller than people sometimes assume.
- **Neuropeptides cluster tightly in the 1k–3k band.** No single
  neuropeptide breaks into the same volume bracket as the classical
  small-molecule transmitters.
- **Three of the bottom six are opioid peptides or releasing
  hormones** (TRH, MCH, endorphin, enkephalin, dynorphin) — historically
  central but not heavily worked on in the recent decade.

## Bottom 6 (least popular of the 36 candidates)

| Rank | Molecule                          | Papers | Group          |
|-----:|-----------------------------------|-------:|----------------|
|   1  | thyrotropin-releasing hormone     |    279 | neuropeptide   |
|   2  | neurotensin                       |    397 | neuropeptide   |
|   3  | endorphin                         |    399 | opioid peptide |
|   4  | melanin-concentrating hormone     |    406 | neuropeptide   |
|   5  | galanin                           |    495 | neuropeptide   |
|   6  | enkephalin                        |    507 | opioid peptide |

## What the pipeline does

For each candidate molecule the script builds a PubMed query of the
form

```
(canonical phrases [tiab] OR (abbreviation[tiab] AND context[tiab]))
   AND neuro_scope
   AND ("2015"[PDAT] : "2025"[PDAT])
```

`neuro_scope` is a fixed clause requiring the paper to also mention
`brain` / `neuron*` / `neural` / `synap*` / `neurotransmit*` /
`neuromodulat*` / `CNS` / `central nervous system`. Without this clause
the comparison silently rewards molecules with large non-CNS
literatures: ATP would be dominated by energy-metabolism papers,
nitric oxide by cardiovascular work, vasopressin by renal physiology.
The scope clause makes "popularity" mean "popularity as a neural
signaling topic".

Disambiguated abbreviations follow the same pattern as the
brain-regions project: short, ambiguous tokens (5-HT, ACh, AVP, CCK,
NPY, VIP, CGRP, CRH, CRF, GnRH, TRH, MCH, H2S, ATP) are searched as
`"ABBR"[tiab] AND (domain_term[tiab] OR …)` so they don't pull in
unrelated literature.

## Running it

```bash
python3 run.py --email YOU@example.com
```

Optional:

- `--api-key NCBI_API_KEY` — bumps NCBI's rate cap from ~3/s to ~10/s
- `--sleep 0.34` — seconds between requests (default works without an API key)
- `--dry-run` — print the queries without calling NCBI

Runtime: ~15 seconds. Dependencies: Python 3.7+ and `matplotlib`.

Outputs:

- `queries.json` — every query, written before any fetch
- `nts.csv` / `nts.json` — counts, log values, ESearch URLs, query date
- `prevalence.png` — the lollipop chart

Each row in `nts.csv` carries the exact ESearch URL used; you can paste
any URL into a browser and reproduce the count.

## Caveats

- **Counts are a bibliometric proxy** for term prevalence in titles and
  abstracts. They are not a citation count, not impact, not a measure
  of biological importance.
- **The neuro-scope filter is a choice, not the truth.** It excludes
  papers that talk about a molecule without mentioning `brain` /
  `neuron` / `synap*` etc. in title or abstract. Many legitimate neuro
  papers will fail that filter; many non-neuro papers will pass. Treat
  the numbers as ordinal, not absolute.
- **The candidate list is opinionated.** I included classical
  small-molecule transmitters, the most-studied neuropeptides,
  gasotransmitters, purinergic signaling, and endocannabinoids.
  Molecules at the boundary (allopregnanolone and other neurosteroids,
  GLP-1, leptin, ghrelin, angiotensin) were left out — they're often
  classified as hormones rather than neurotransmitters, and including
  them would inflate the field with very large non-CNS literatures.
- **PubMed normalization quirks.** The same gotcha as in the
  brain-regions project: bare `"ATP"`/`"H2S"`/`"CO"` etc. without
  context are intentionally avoided where they would leak into
  unrelated metabolic or atmospheric literatures.
- **Counts drift.** PubMed grows daily; a re-run will give slightly
  different numbers. The CSV records the query date.

## Related work

- **[neuro-whitespace](https://github.com/koerding/neuro-whitespace)** —
  the sister project that runs the same pipeline over ~100 brain
  regions. README there has its own "Related work" section pointing to
  the broader neuroscience-text-mining literature (Yarkoni et al. 2011
  Neurosynth, Dockès et al. 2020 NeuroQuery, French et al. 2009/2012,
  Simpson et al. 2021 Hidden Brain, Stoeger et al. 2018 on understudied
  genes).

## License

MIT. See `LICENSE`.
