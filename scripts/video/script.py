"""Narration of the oktopy video: one entry per scene (name, transition into the next scene, lines).
The framework comes first; Parkinson's and Alzheimer's disease are its two applications. "oktopy" is spelled
"Okto-pie" for the speech engine (like numpy, scanpy). Numbers come from assets/*.json (scripts/video/data_prep.py),
public data only; the Alzheimer's verdict changes from two to five datasets are from ad_sc_claims/EFFORT.md."""

SCENES = [
    ("opening", "fadeblack", [
        "Single-cell studies are rewriting what we know about disease in the human brain.",
        "But how many of their conclusions hold up, across datasets, across cohorts, and as new data arrive?",
        "This is Okto-pie: a framework that turns published claims into living, testable evidence.",
    ]),
    ("need", "smoothleft", [
        "In every field, dozens of groups profile tissue one nucleus at a time, and every paper reports its own "
        "conclusions.",
        "Most studies include only a handful of donors, often from a single region, each analysed with its own "
        "pipeline.",
        "When results disagree, or appear only once, it is hard to tell what describes the disease, and what "
        "describes a single cohort.",
    ]),
    ("donors", "circleopen", [
        "There is also a statistical trap. This dataset holds ninety thousand nuclei, yet they come from just "
        "thirty-two people.",
        "Nuclei from one person are not independent. Counting them as replicates makes almost any difference look "
        "significant.",
        "So in Okto-pie, the unit of evidence is always the donor.",
    ]),
    ("framework", "zoomin", [
        "Okto-pie connects four pieces.",
        "A claim database, where every published conclusion becomes a structured, testable record.",
        "A data corpus: public datasets, harmonised, with donors as the unit.",
        "A method registry, which picks every test from community best practices, and is updated as they change.",
        "And an AI agent, which reads, tests and answers through all three.",
    ]),
    ("claims", "fade", [
        "Claims are extracted from each paper by AI agents, and checked against a common schema.",
        "Each records what changes, in which cells, regions and direction, in which comparison, the genes involved, "
        "and a short quote showing exactly where it came from.",
    ]),
    ("harmonise", "smoothup", [
        "Each dataset enters the corpus through one small loader: raw counts, donor metadata, and the same cell "
        "classes, checked against marker genes.",
        "Nuclei are then summed into one profile per donor, region and cell type, the unit every test uses.",
    ]),
    ("registry", "fade", [
        "For every kind of claim, the registry names a primary test and its alternatives, ranked by the single-cell "
        "best-practices book and independent benchmarks.",
        "Expression changes use donor-level pseudobulk models, gene programmes a donor score, and cell proportions a "
        "compositional test.",
        "And every test is itself tested, on shuffled labels. A popular gene-set test raised false alarms in twelve "
        "percent of shuffled comparisons, so it was replaced by a donor score, at four percent.",
        "When best practice changes, the registry changes, every claim is re-tested, and every verdict that moves "
        "is explained.",
    ]),
    ("retest", "smoothleft", [
        "Then every claim is re-tested: first in its own data, and then in every other dataset that can test it.",
        "Each test has a clear outcome: reproduced, same direction only, not reproduced, or contradicted.",
    ]),
    ("rating", "fadeblack", [
        "The results are pooled across datasets by meta-analysis, and each claim receives a verdict and a certainty, "
        "in the spirit of the GRADE framework.",
        "Here, three microglial genes rise in sixteen datasets. Pooled, the increase holds: supported, with high "
        "certainty.",
        "Certainty drops when datasets disagree, when the evidence comes from other regions, when there are too few "
        "donors, or when it comes from the source cohort itself.",
    ]),
    ("results", "radial", [
        "One framework, two diseases. In Parkinson's disease, three hundred and seventy-seven published claims meet "
        "eighteen datasets: one hundred and thirty-six are supported, one hundred and four inconclusive, and only a "
        "handful contradicted.",
        "In Alzheimer's disease, two hundred and four claims from eight papers, set up with configuration and a few "
        "hundred lines of field-specific code.",
        "Untested does not mean false: it shows where new data are needed.",
    ]),
    ("living", "fade", [
        "Because every test is code and every dataset is harmonised, the evidence stays alive.",
        "When the Alzheimer's corpus grew from two datasets to five, twenty-six claims changed verdict: thirteen "
        "supported claims became inconclusive, six inconclusive ones became supported, and eighteen claims reached "
        "high certainty for the first time.",
        "And any new idea can be tested across every dataset at once.",
    ]),
    ("question", "fadeblack", [
        "This is where the AI agent comes in. Ask a question, in plain language.",
        "If the claim database already holds the answer, the agent replies with the verdict, its certainty, and the "
        "claims it rests on.",
        "If not, it designs a new donor-level analysis with the registry's methods, runs it across the whole corpus, "
        "rates the result like any other claim, and stores it, so the next person gets the answer at once.",
    ]),
    ("outputs", "fadeblack", [
        "Everything is open: the claim database, a knowledge graph that links claims, genes, cell types, regions and "
        "datasets, a browsable atlas, and a server that any AI assistant can query, with cited evidence.",
    ]),
    ("close", None, [
        "Okto-pie. Every claim. Every dataset. Donor by donor.",
        "A living record of what single-cell studies agree on, ready for the next field.",
    ]),
]

LEAD, GAP, TAIL, XFADE = 0.9, 0.5, 1.1, 0.9   # seconds: before the first line, between lines, after the last, transition
