---
{"dg-publish":true,"permalink":"/statistics/longitudinal-data-analysis/","dg-note-properties":{"modified":"2026-12-08T15:31:24+02:00"}}
---

# Approaches to Longitudinal Data Analysis in RCTs

## Introduction

In randomised clinical trials (RCTs), continuous outcomes are frequently measured at baseline and at multiple post-baseline time points. Although analysing these data may initially appear straightforward, the way in which **baseline measurements** are incorporated into the statistical model can influence treatment effect estimates, statistical efficiency and the handling of missing data. Three commonly used approaches are:
- Longitudinal Data Analysis (LDA)
- Constrained Longitudinal Data Analysis (cLDA)
- Analysis of Covariance (ANCOVA)

All three approaches can be implemented within a Mixed Model for Repeated Measures (MMRM) framework. 

Consider a two-arm randomised controlled trial with a continuous outcome measured at three time points:

- Baseline (t=0)
- First follow-up (t=1)
- Second follow-up (t=2)

Let $Y_{it}$ denote the outcome of participant $i$ at time $t,$ and $G_i$ denote treatment allocation:

$G_i= \begin{cases} 0, & \text{Control}\\ 1, & \text{Treatment} \end{cases}$

The objective is to estimate the treatment effect at each post-baseline time point while accounting for the **correlation** between repeated measurements **within participants**.

## 1. Longitudinal Data Analysis (LDA)

In conventional, unconstrained LDA, baseline and post-baseline measurements are treated as dependent variables. The model includes the main effects of treatment and time, together with their interaction: 
$\begin{aligned} Y_{it}={}&\beta_0+\beta_1G_i\\ &+\beta_2I(t=1)+\beta_3I(t=2)\\ &+\beta_4G_iI(t=1)\\ &+\beta_5G_iI(t=2)+\varepsilon_{it} \end{aligned}$

The corresponding population means are:

| **Time**    | **Control**       | **Treatment**                     |
| ----------- | ----------------- | --------------------------------- |
| Baseline    | $\beta_0$         | $\beta_0+\beta_1$                 |
| Follow-up 1 | $\beta_0+\beta_2$ | $\beta_0+\beta_1+\beta_2+\beta_4$ |
| Follow-up 2 | $\beta_0+\beta_3$ | $\beta_0+\beta_1+\beta_3+\beta_5$ |

The defining characteristic of unconstrained LDA is that it allows different baseline population means between treatment groups.

```
library(mmrm)
fit_LDA <- mmrm(outcome ~ arm * time + us(time | id), data = df_long)
```
Here, `us(time | id)` specifies an unstructured within-participant covariance matrix.

## 2.  Constrained Longitudinal Data Analysis (cLDA)

Constrained LDA modifies the conventional longitudinal model by imposing equality of the baseline population means. This constraint can be **justified by randomisation**. Provided that baseline measurements are obtained before treatment exposure, treatment allocation is independent of the baseline outcome: $G_i\perp Y_{i0}$

$E(Y_{i0}\mid G_i=1) = E(Y_{i0}\mid G_i=0)$ (This does not imply that the observed sample baseline means **must** be identical; they are **in expectation**. Chance baseline imbalances are entirely compatible with successful randomisation.)

The constrained model becomes:

$\begin{aligned} Y_{it}={}&\beta_0\\ &+\beta_2I(t=1)+\beta_3I(t=2)\\ &+\beta_4G_iI(t=1)\\ &+\beta_5G_iI(t=2)+\varepsilon_{it} \end{aligned}$

Compared with unconstrained LDA, the baseline treatment effect is constrained to zero ($\beta_1=0$).

| **Time**    | **Control**       | **Treatment**             |
| ----------- | ----------------- | ------------------------- |
| Baseline    | $\beta_0$         | $\beta_0$                 |
| Follow-up 1 | $\beta_0+\beta_2$ | $\beta_0+\beta_2+\beta_4$ |
| Follow-up 2 | $\beta_0+\beta_3$ | $\beta_0+\beta_3+\beta_5$ |

Because the baseline population means are equal, the difference in change from baseline coincides with the between-group difference at follow-up. The treatment-by-time coefficients therefore directly represent the treatment effects at the respective follow-up visits.

```
df_long$trt_F1 <- with(
  df_long,
  as.integer(arm == "Treatment" & time == "F1")
)

df_long$trt_F2 <- with(
  df_long,
  as.integer(arm == "Treatment" & time == "F2")
)

fit_cLDA <- mmrm(
  outcome ~ time + trt_F1 + trt_F2 + us(time | id),
  data = df_long
)
```

Both treatment indicators are zero at baseline, ensuring that the two treatment groups share a common fitted baseline mean.

Simply removing the treatment main effect from a conventional interaction formula is not necessarily sufficient, because R’s factor parameterisation may still introduce a baseline treatment contrast.

## 3. Analysis of Covariance (ANCOVA)

Unlike LDA and cLDA, ANCOVA treats the **baseline measurement as an explanatory variable** rather than a dependent variable. For a single follow-up measurement, the conventional ANCOVA model is:

$Y_{i1}=\alpha+\delta G_i+\gamma Y_{i0}+\varepsilon_i$

Here, $\delta$ represents the baseline-adjusted treatment effect, while $\gamma$ represents the association between baseline and follow-up measurements.

For multiple follow-up visits, ANCOVA can be extended to a repeated-measures framework:

$Y_{it}= \alpha_t+\delta_tG_i+\gamma_tY_{i0} +\varepsilon_{it}, \quad t\in\{1,2\}$

The **baseline** regression coefficient is **allowed to vary across follow-up visits**. Unlike cLDA, ANCOVA does **not explicitly model or constrain the distribution of baseline measurements**

```
df_ANCOVA <- df_long %>%
  group_by(id) %>%
  mutate(
    baseline = outcome[match("Baseline", time)]
  ) %>%
  ungroup() %>%
  filter(time != "Baseline") %>%
  mutate(time = droplevels(time))

fit_ANCOVA <- mmrm(
  outcome ~ arm * time + baseline * time +
    us(time | id),
  data = df_ANCOVA
)

```

The baseline-by-time interaction allows the relationship between baseline and subsequent measurements to differ across follow-up visits.

## Conditional vs Joint Modelling

The fundamental statistical distinction between ANCOVA and cLDA lies in the distribution being modelled. 
* ANCOVA models the conditional distribution of post-baseline outcomes given the baseline measurement:  $f(Y_1,Y_2\mid Y_0,G)$
* In contrast, cLDA models the joint distribution of baseline and post-baseline measurements: $f(Y_0,Y_1,Y_2\mid G)$ which can be factorized $f(Y_0,Y_1,Y_2\mid G) = f(Y_0\mid G) f(Y_1,Y_2\mid Y_0,G)$. Under the standard Gaussian cLDA model, with a common baseline mean and covariance structure across treatment groups: $f(Y_0\mid G)=f(Y_0)$. 

With complete data and compatible mean and covariance specifications, cLDA and ANCOVA yield identical treatment effect estimates and are asymptotically equivalent in terms of statistical efficiency. Nevertheless, finite-sample standard errors, confidence intervals and degrees of freedom may differ depending on covariance estimation and the inferential procedures employed, such as the Satterthwaite or Kenward–Roger methods. These differences arise because ANCOVA estimates baseline adjustment explicitly through regression coefficients, whereas cLDA estimates it implicitly through the joint covariance structure. In the presence of missing baseline measurements, the equivalence between the two approaches generally no longer holds.


## References 

1. Coffman CJ, Edelman D, Woolson RF. To condition or not condition? Analysing ‘change’ in longitudinal randomised controlled trials. _BMJ Open_. 2016;6:e013096. doi:10.1136/bmjopen-2016-013096.
2. Vickers AJ, Altman DG. Analysing controlled trials with baseline and follow up measurements. _BMJ_. 2001;323:1123–1124. doi:10.1136/bmj.323.7321.1123.
3. Liu GF, Lu K, Mogg R, Mallick M, Mehrotra DV. Should baseline be a covariate or dependent variable in analyses of change from baseline in clinical trials? _Statistics in Medicine_. 2009;28:2509–2530. doi:10.1002/sim.3639.