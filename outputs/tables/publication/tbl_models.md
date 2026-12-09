Table: Bayesian model specifications {#tbl-models}

|Outcome                                            |Family                    |Fixed effects                                  |Random effects                            |
|:--------------------------------------------------|:-------------------------|:----------------------------------------------|:-----------------------------------------|
|H1. Direct accuracy (A–B/B–C)                      |Bernoulli, logit          |Group × Time × Pair                            |Participant + Triplet: Time × Pair slopes |
|H2. A–C accuracy at T2                             |Bernoulli, logit          |Group                                          |Participant + Triplet intercepts          |
|H3. log1p choice RT                                |Gaussian, identity        |Trial type × Group                             |Participant + Triplet: Trial type slopes  |
|H4. A–C source ratings at T2                       |Cumulative ordinal, logit |Group                                          |Participant + Triplet intercepts          |
|H5. A–C accuracy from source                       |Bernoulli, logit          |A–B and B–C source (monotonic ordinal) × Group |Participant + Triplet intercepts          |
|H6a. A–C accuracy from weakest T1 premise strength |Bernoulli, logit          |Weakest T1 premise strength × Group            |Participant + Triplet intercepts          |
|H6b. A–C accuracy from premise count               |Bernoulli, logit          |Count of correct premises × Group              |Participant + Triplet intercepts          |

