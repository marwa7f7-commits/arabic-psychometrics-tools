# Arabic Psychometrics Tools

[![Psychometrics checks](https://github.com/marwa7f7-commits/arabic-psychometrics-tools/actions/workflows/psychometrics.yml/badge.svg?branch=main)](https://github.com/marwa7f7-commits/arabic-psychometrics-tools/actions/workflows/psychometrics.yml)
[![R](https://img.shields.io/badge/R-276DC3?logo=r&logoColor=white)](R/)
[![Python](https://img.shields.io/badge/Python-3776AB?logo=python&logoColor=white)](python/)
[![License MIT](https://img.shields.io/badge/License-MIT-147D64)](LICENSE)
[![Cite this software](https://img.shields.io/badge/Cite-CFF-6747A0)](CITATION.cff)

Research scripts in R and Python for evaluating Arabic-language psychological scales. The toolkit includes synthetic data, worked examples, Arabic guides and reproducible checks. The current development version has been tested on simulated data. Review the model assumptions and scoring rules for your study before using results in research.

<div dir="rtl">

## أدوات القياس النفسي العربية

يوفر المشروع ثماني أدوات لفحص بيانات البنود وتقدير الثبات ودراسة البنية العاملية وتكافؤ القياس وأدلة الصدق وبناء جداول الدرجات. ابدئي بتجربة البيانات الاصطناعية، ثم راجعي دليل الأداة ومفتاح تصحيح المقياس قبل استخدام بياناتك. نتائج المثال تعليمية ولا تصلح للتشخيص أو كمعايير سكانية.

</div>

## Run the example

Download the repository, extract it and open a terminal in the directory containing the R, python and psychometrics-demo folders. Choose one command. The first example requires only base R or Python 3.9+.

```sh
Rscript R/01_data_preparation.R
```

```sh
python python/01_data_preparation.py
```

Look in the new folder under outputs. In the original example, 600 records should produce zero flags. The corrected subscale sums for S001 are 18, 15 and 14. If the results differ, check your input folder before continuing.

## Choose an analysis

| Task | R | Python | الدليل العربي |
|---|---|---|---|
| Screen, reverse-score and sum | [01](R/01_data_preparation.R) | [01](python/01_data_preparation.py) | [تجهيز البيانات](docs/ar/01_data_preparation.md) |
| Descriptives and item analysis | [02](R/02_item_analysis.R) | [02](python/02_item_analysis.py) | [تحليل البنود](docs/ar/02_item_analysis.md) |
| Reliability and uncertainty | [03](R/03_reliability.R) | [03](python/03_reliability.py) | [الثبات](docs/ar/03_reliability.md) |
| Exploratory factor analysis | [04](R/04_efa.R) | [04](python/04_efa.py) | [التحليل الاستكشافي](docs/ar/04_efa.md) |
| Confirmatory factor analysis | [05](R/05_cfa.R) | [05](python/05_cfa.py) | [التحليل التوكيدي](docs/ar/05_cfa.md) |
| Independent-group invariance | [06](R/06_invariance.R) | [06](python/06_invariance.py) | [تكافؤ القياس](docs/ar/06_invariance.md) |
| Convergent and discriminant evidence | [07](R/07_validity.R) | [07](python/07_validity.py) | [أدلة الصدق](docs/ar/07_validity.md) |
| Empirical reference tables | [08](R/08_norms.R) | [08](python/08_norms.py) | [جداول الدرجات](docs/ar/08_norms.md) |

## Additional dependencies

Install the packages required for the full toolkit in R and in your Python environment. The reference checks also use psych and GPArotation.

```r
install.packages(c("lavaan", "semTools", "psych", "GPArotation"))
```

```sh
python -m pip install numpy scipy matplotlib
```

Python 05 and 06 call Rscript. The default Python 07 example also needs Rscript to generate CFA results. With an existing CFA output folder, Python 07 can instead read the reports directly. Ensure Rscript is on PATH. The full tests require both runtimes.

## Study design and data care

- The [demo](psychometrics-demo/demo_guide.md) uses group A for exploration and group B for confirmation. Group membership is fictional. Select your own samples according to the research design.
- Keep an untouched copy of the raw responses. Enter integer categories and reverse keys in the codebook. Keep real data and individual reports outside the repository. Never publish clinical records, identifiers or restricted scale content.
- Run 01 first to inspect issues. Resolve missing and repeated IDs at the source. Check response ranges, reverse keys, missingness and category counts before interpreting scores.
- The default example uses a simple factor structure. The ordinal invariance workflow requires 4–10 categories observed in every group. The norms are unweighted empirical summaries. See the Arabic guides for restrictions and example commands.

## Verification and citation

Run the relevant check in [tests](tests/) from the project root, for example `python tests/check_preparation.py`. For the synthetic reference comparisons run `Rscript tests/reference_review.R`. Review the saved CSV and package versions. Successful tests do not establish clinical validity.

Use [CITATION.cff](CITATION.cff) for citation metadata and record the commit you used in your study. The code is distributed under the [MIT License](LICENSE).
