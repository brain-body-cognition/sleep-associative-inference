# SleepGen public dataset codebook

## Trial-level data

File: \`data/processed/df_primary.csv\` (R object: \`df_primary.rds\`). One row per test trial for the 167 participants in the analysis sample.

Session 1 (T1) contains 40 premise trials (20 A–B and 20 B–C) followed by confidence ratings. Session 2 (T2) contains 40 premise trials and 20 A–C inference trials, each followed by a source rating. Variables that apply only to one session are \`NA\` in the other.

| Variable | Type | Values | Description |
| --- | --- | --- | --- |
| \`id\` | character | \`P001\`–\`P167\` | Release-specific participant code, shared with \`participants.csv\` and the fitted models. |
| \`group\` | character | \`AM_PM\`, \`PM_AM\` | Schedule. AM_PM: Session 1 in the morning, Session 2 in the evening. PM_AM: Session 1 in the evening, Session 2 the next morning. |
| \`session\` | character | \`first\`, \`second\` | Task session. |
| \`time_point\` | character | \`T1\`, \`T2\` | Immediate test (T1, Session 1) or delayed test (T2, Session 2). |
| \`type\` | character | \`ab\`, \`bc\`, \`ac\` | Trial type. \`ac\` trials occur at T2 only. |
| \`association_type\` | character | \`Direct\`, \`Indirect\` | Direct for studied pairs (A–B, B–C); Indirect for A–C inference trials. |
| \`item\` | integer | 1–20 | Triplet (A–B–C set) identifier. |
| \`trial_number\` | integer | | Trial position within the session. |
| \`correct\` | integer | 0, 1 | Accuracy of the two-alternative choice. Timeouts are coded 0. |
| \`choice_timeout\` | logical | | TRUE when no choice was recorded within the 5,000-ms response window (missing response, missing response time, or response time above 4,999 ms). |
| \`reaction_time\` | numeric | ms | Choice response time. Response-time analyses exclude timeouts. |
| \`d_learning_confidence\` | integer | 1–3, NA | T1 confidence after each premise choice: 1 = definitely correct, 2 = probably correct, 3 = just guessing (lower values indicate higher confidence). NA at T2 and on timeouts. |
| \`d_source_confidence\` | integer | 1–5, NA | T2 source rating after each choice, recoded so that 1 = definitely indirect and 5 = definitely direct (participants saw the reverse orientation). NA at T1 and on timeouts. |
| \`d_correct\` | integer | 0, 1, NA | Source classification at T2: 1 when a direct pair was rated 4–5 or an A–C trial was rated 1–2; 0 otherwise, including the midpoint (3). NA at T1 and on timeouts. |
| \`d_reaction_time\` | numeric | ms | Response time for the confidence or source rating. NA on timeouts. |
| \`sss_v1jd\` | integer | 1–7, NA | Stanford Sleepiness Scale at Session 1 (1 = wide awake, 7 = sleep onset soon). Repeated on every row for the participant. One participant has no Session 1 rating. |
| \`sss_wxua\` | integer | 1–7 | Stanford Sleepiness Scale at Session 2. |

## Participant-level data

File: \`data/processed/participants.csv\` (R object: \`participants.rds\`). One row per participant.

| Variable | Type | Description |
| --- | --- | --- |
| \`id\` | character | Release-specific participant code. |
| \`group\` | character | Schedule, as above. |
| \`sss_v1jd\` | integer | Stanford Sleepiness Scale at Session 1. |
| \`sss_wxua\` | integer | Stanford Sleepiness Scale at Session 2. |
| \`gap_hours\` | numeric | Retention interval in hours, from the first retained choice trial of Session 1 to the first retained choice trial of Session 2. |
