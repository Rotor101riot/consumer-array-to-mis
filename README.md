# Consumer array DNA → VCF → Michigan Imputation Server

Field notes from converting a MyHeritage GSA export into a form the Michigan Imputation
Server 2 will actually accept, for **HLA typing** and **genome-wide imputation**.

The public documentation covers none of the traps below. Every rule in the table was found by
hitting the failure first, and each quotes the server's exact error string.

Typing was done for one person, on one consumer array, build 37. It is research-grade output,
not clinical serology.

---

## Why this exists

The Michigan docs (and the official `genepi/23andme-tools` converter) are built around 23andMe
exports. A MyHeritage CSV has a different layout and a different allele convention, and
`plink2` produces a VCF whose shape MIS rejects in three separate ways. Each rejection looks
like a data problem; two of them are format problems and one is an undocumented hard rule.

None of these are discoverable from the docs. The server's error messages are, thankfully,
specific — so they are reproduced verbatim below.

## Failures, exact strings, and fixes

| # | Failure (verbatim) | Cause | Fix |
|---|---|---|---|
| 1 | `At least 5 samples must be uploaded.` | MIS2 requires ≥5 sample columns in every VCF | Duplicate the real sample as `ID_1`…`ID_5`, identical genotypes. Harmless to QC. |
| 2 | `Writing VCF version VCF4_3 is not implemented` | `plink2` emits `VCFv4.3` by default | Emit `VCFv4.2` and BGZF with `plink2 --export vcf-4.2 bgz` |
| 3 | `Invalid Alleles` on ~80% of sites, then `More than 100 allele switches have been detected. Imputation cannot be started!` | `plink2` writes `ALT="."` for every homozygous call; MIS scores those invalid, so only ~2% of sites survive and the switch counter trips | Emit **only informative sites** (het → `0/1`, hom-alt → `1/1`); never write a hom-ref record |
| 4 | `This reference panel doesn't support chromosome 1. File ./1.sites.gz not found.` | The HLA app's reference panel is chr6-only | Send the HLA job `chr6.vcf.gz` **alone**; the genotype app takes all chromosomes |
| 5 | `chrX is present in the input file, but no sex information was provided` (plink2) | `plink2` needs sex for haploid chromosomes | `--update-sex sex.txt` (one line per sample, `1` = male) |

Measured effect of fix #3 on the chr6 file: 43,110 input sites → 999 usable, **873 allele
switches**, hard stop. After the fix: **0 switches, 0 invalid, 2,674 matched sites, 3 excluded**.
On the genome job: **0 switches, 0 strand flips, 99.38% reference overlap**, 162,732 sites kept.

## Prerequisites

Roughly 5 GB of disk (the hg19 reference alone is 3.2 GB), and:

```bash
curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /tmp bin/micromamba
install -m755 /tmp/bin/micromamba ~/.local/bin/micromamba        # no sudo needed
micromamba create -y -p ~/.local/envs/hla -c conda-forge -c bioconda plink2
# bcftools, if wanted, from bioconda ONLY — a mixed solve stalls for 10+ minutes and times out:
micromamba install -y -p ~/.local/envs/hla -c bioconda --strict-channel-priority bcftools
```

The hg19 reference: `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz`.

## Steps

1. **Parse the export.** Split on `,`, strip quotes. Codes `I` and `D` are indels with no
   sequence attached — drop them. Map `23`→`X`, `24`→`Y`, `25`→`MT`.
2. **Set REF from the reference genome**, not from the export. The export's first allele is
   whichever the array ordered.
3. **Emit only informative sites** — het as `0/1`, hom-alt as `1/1`. Skip hom-ref entirely.
   Target sites are allele-distinct from REF, which is what MIS wants.
4. **Five identical sample columns**, header `VCFv4.2`, coordinates hg19, sorted by position.
5. **BGZF each chromosome:** `plink2 --vcf chrN.vcf --export vcf-4.2 bgz --out chrN`.
6. **chrX only:** `--update-sex sex.txt`.
7. **Sanitise sample IDs** (e.g. `AUS001_1`) so no name leaves the house.

`scripts/build_vcf.py` does steps 1–4 and streams the reference once (~9 minutes on a laptop
for 600k sites; memory stays flat).

## Submitting

HLA panel: `Four-digit Multi-ethnic HLA reference panel v2 (GRCh37/hg19)` — ~20k whole genomes
across five populations, chr6 only, Eagle v2.4.

Genome panel: `1000G Phase 3 v5 (GRCh37)`, EUR, Eagle v2.4, r² 0.3, QC + Imputation.

Tick **AES256** and **both** consent boxes, or submit silently no-ops. Upload the files by
setting `#files` through CDP rather than clicking a picker dialog.

## Checking the QC numbers

QC reports these counters before imputation starts — read them, they are the whole game:

- `Allele switch` / `Strand flip` — must be **0**
- `Invalid alleles`, `NonSNP sites`, `Monomorphic sites`, `Duplicated sites` — should be **0**
- `Reference Overlap` — higher is better; 99%+ means the build and strand agree with the panel

If switches exceed 100 the run aborts. Fix the input, do not retry the same files.

## Local fallback: HIBAG, nothing uploaded

HIBAG will type from the same array locally, but the only public model,
`European-HLA4-hg19`, was fitted on 1M/Omni chips. Against GSA input expect **~10% SNP
coverage** and a `>50% SNPs are missing` warning; the four-digit calls are provisional and
useful mainly as a cross-check. Saved model objects are class `hlaAttrBagObj`, not
`hlaAttrBagClass` — load them through `hlaModelFromObj()` or `hlaPredict` refuses.

Cross-check every call against tag SNPs: `rs2187668` (DQ2.5), `rs7454108` (DQ8), `rs7775228`
(DQB1\*06:02, protective) — plus `rs2476601` (PTPN22), `rs689` (INS), `rs3087243` (CTLA4),
`rs1990760` (IFIH1) for type 1 diabetes beyond the MHC.

## Privacy

Input is deleted from the server once used; results come AES-encrypted with a one-time
password and a 7-day window. Source is public (`genepi/imputationserver`). The file still
leaves your machine — sample IDs are the only thing you can strip.

## Caveats

- The HLA panel is G-group resolution: exons only, amino acids outside the binding groove
  approximated.
- Consumer arrays are not clinical tests. Confirm anything load-bearing serologically.
- Everything here is hg19/GRCh37. GRCh38 needs `chr`-prefixed contigs and a different panel.

## License

MIT.
