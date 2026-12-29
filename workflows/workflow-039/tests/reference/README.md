# Reference data and recorded measurements

Two kinds of thing live here, and the distinction matters:

**Measured outcomes.** [`gate-b-controls.md`](gate-b-controls.md) records what each Gate B
control actually produced — the numbers, where they were measured, by what version of what,
and the verdict. It is the evidence behind the gate table in
[`../README.md`](../README.md), and the gate table is a summary of it rather than the other
way round.

**Reference inputs.** Clinical-stage antibody sequences, solved Fv coordinate files and
published TAP web-server output, once any of them exists here. None does yet, which is why
five of the nine Gate B controls carry a `blocked_on` field in `../fixtures.json`.

Anything added here carries its provenance in the same commit: where it came from, when it
was retrieved, and what it is licensed under. A sequence with no recorded source cannot be
used as evidence, because the claim "this is a clinical-stage antibody" is then itself
unverified (§D14).

Reference structures are **untrusted input**. They stay in this directory, nothing is
executed from it, and every `python3` in the suite runs with `-I` so a file dropped beside a
script cannot be imported in place of a stdlib module.
