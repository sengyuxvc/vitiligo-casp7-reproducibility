# GSE311770 CASP7 singularity sensitivity audit

This is a post hoc model-robustness sensitivity analysis prompted by the singular fit of the original frozen supportive CASP7 mixed model. It is not a preregistered or replacement primary analysis.

- Original frozen model: slope 0.307; 95% CI 0.013 to 0.600; P = 0.041; singular fit = TRUE.
- Patient-fixed-effect model: slope 0.307; 95% CI -0.000 to 0.614; P = 0.050.
- Patient-level slope analysis: mean 0.307; 95% CI -0.028 to 0.642; t-test P = 0.071; exact sign-flip P = 0.067 (4,194,304 assignments).
- Positive patient-level slopes: 15/22; negative slopes: 7/22.

The point estimate is algebraically identical in this balanced triplet design, but uncertainty differs by model. Directional consistency does not remove the singularity limitation or convert the discovery trend into independent replication.
