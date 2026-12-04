# TOI-2096 frozen-clock stack

Apply the [TOI-1749 phase-stack protocol](../toi1749-stack/PROTOCOL.md) unchanged to all five post-training sectors for TOI-2096: 40, 41, 47, 53 and 60. Exclude training sectors 14, 20 and 21. Use the period-guided linear and modulated clocks from the frozen capped-mask fit and verify all on-clock depths against their saved values. Include sector 60 on the same terms as the other four sectors.

The primary statistic is the equal-weight mean of sector median depths. Retain the 64 common phase offsets, 9,999 paired sector-wise randomizations, two-clock maximum comparison, one-sided positive-depth criterion at adjusted p ≤ 0.05, and descriptive 10,000-draw sector bootstrap. Use the same seeds, omission check and minimum event coverage as the linked protocol. The five sectors belong to one star and were previously scored individually.
