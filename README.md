# Arabic Psychometrics Tools

A research toolkit in development for researchers who adapt, evaluate, and interpret Arabic-language psychological scales in clinical and community samples.

**Project status** · Planning and documentation. The R and Python scripts are under development. No analyses are runnable yet.

## ملخص عربي

<div dir="rtl">

يهدف المشروع إلى مساعدة الباحثين على دراسة الخصائص السيكومترية للمقاييس النفسية الإكلينيكية باللغة العربية باستخدام لغتَي R وPython. يبدأ العمل بفحص بيانات البنود وتصحيحها، ويشمل تقدير الثبات، وجمع أدلة الصدق المرتبطة بالبنية الداخلية، وفحص تكافؤ القياس بين المجموعات، وبناء معايير مرجعية عند توافر عينة مناسبة.

سترافق كل أداة أمثلة ببيانات اصطناعية وإرشادات عربية لقراءة النتائج وكتابتها في الأبحاث. المشروع حاليًا في مرحلة الإعداد، ولم تُنشر أكواد التحليل بعد.

</div>

## Research questions and planned tools

| Research question | Planned analysis | What to report |
| --- | --- | --- |
| Are responses coded correctly? | Check response ranges, missing values and reverse scoring | Flagged items and scoring decisions |
| How consistent are scores on each subscale? | Cronbach’s alpha and model-based McDonald’s omega | Estimates, uncertainty and the model used for omega |
| What factor structure might explain the responses? | Exploratory factor analysis (EFA) with parallel analysis | Factor retention, extraction, rotation and loadings |
| Does a prespecified model fit the data? | Confirmatory factor analysis (CFA) | Estimator, loadings, fit indices and residuals |
| Are scores comparable across groups? | Measurement invariance using multigroup CFA | Constraints tested, model comparisons and supported interpretations |
| How does a score compare with a reference sample? | Norm development | Percentile ranks, sample characteristics and limits of use |

## Getting started

While the scripts are in development, use the example below to plan your data file. Save a UTF-8 CSV with one row per respondent and one column per item. Use a separate column for group membership.

```csv
id,group,item_01,item_02,item_03,item_04
S01,A,1,2,4,3
S02,B,3,4,1,2
S03,A,2,,3,4
```

These fictional rows illustrate the file format only. They are too few for psychometric analysis. In this example, responses range from 1 to 4 and a blank cell indicates a missing response.

Keep a codebook with Arabic item labels, response anchors, subscale membership and scoring direction. For a reverse-keyed item on this 1–4 scale, the recoded response is `5 - response`. Preserve missing values and keep the original responses unchanged.

### Planned workflow

1. Choose R or Python for the analysis you need. Each language will have its own setup guide and list of supported methods.
2. Run the worked example on synthetic data and compare your output with the documented results.
3. Work locally on a copy of your data. Specify item columns, reverse keys, response categories and missing-data rules. Exclude IDs and group labels from scale scores.
4. Choose the analysis that answers your research question. For example, if you have a prespecified two-factor model, start with CFA. When exploring a new structure, plan to evaluate it in an independent sample.
5. Record software versions, estimation choices, warnings and exclusions alongside the results.

## Repository guide

| Path | Purpose |
| --- | --- |
| `R/` | R scripts and setup instructions |
| `python/` | Python scripts and dependencies |
| `data/synthetic/` | Fictional responses and example codebooks |
| `docs/ar/` | Arabic guides to analysis, interpretation and reporting |
| `tests/` | Checks against expected results using synthetic data |

## Interpretation and responsible use

- Reliability estimates apply to scores in a particular sample. Internal consistency alone cannot establish validity or unidimensionality.
- Document how ordinal response categories are handled. For group comparisons, explain which loadings, thresholds or intercepts were constrained and why.
- Describe the population represented by any norms. Avoid generalizing norms from one Arabic-speaking community to another without supporting evidence.
- Keep participant records and clinical reports out of this repository, including issues and pull requests. Share only synthetic examples and materials you have permission to distribute.

## Contributing

Suggestions in Arabic and English are welcome. To propose an analysis, describe the research question, the response format and the output you would find useful. Include a small synthetic example if possible.

## License

An open-source license is planned. The license has not yet been selected. 
