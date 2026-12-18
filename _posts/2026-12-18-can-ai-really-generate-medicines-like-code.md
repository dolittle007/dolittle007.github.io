---
layout: post
title: "Can AI Really Generate Medicines Like Code?"
description: "An analytical look at Dawn Capital's December 2026 AI x Biology thesis—from the 6.5-to-4.7 Phase II attrition math to internalized model constraints and programmable wet labs as inference infrastructure."
date: 2026-12-18
category: opinion
comments: true
tags: [Bioinformatics, AI in Biology, Drug Discovery, Clinical Trials, Foundation Models, Personal Perspective]
image: /figures/2026-12-18-can-ai-really-generate-medicines-like-code/cover.jpg
---

![In silico generative protein models connected in a closed feedback loop with automated wet-lab multi-well assays and cellular readouts](/figures/2026-12-18-can-ai-really-generate-medicines-like-code/cover.jpg)

_Why zero fully AI-designed drugs have won approval so far, why lifting Phase II survival from 29% to 40% is the real economic lever, and why wet-lab ground truth still sets the clock._

Whenever the question comes up of whether generative AI is about to produce new medicines as fast as it writes code, I start with two numbers: **zero** and **29%**.

**Zero** is the number of fully _de novo_, from-scratch AI-designed drugs that have received regulatory approval to date. **29%** is the historical Phase II clinical trial survival rate—the stage where an experimental molecule first has to demonstrate efficacy in human patients. At current attrition rates, **~6.5 drug candidates** must enter Phase II for **1 medicine** to reach approval. Lift Phase II success from **29% to 40%**, holding every downstream transition fixed, and that requirement drops to **~4.7 candidates**—cutting expensive late-stage programs per approved drug by **more than 25%**.

<!--more-->

Yesterday, Shamillah Bankiya, Andrea Guariglia, and Alex Tsylnitska at Dawn Capital published one of the sharper venture analyses I have read on this space: [_"The future of AI is biology"_](https://www.dawncapital.com/content-hub/the-future-of-ai-is-biology/) (December 17, 2026). Rather than repeating the familiar Silicon Valley pitch that scaling GPU clusters will turn drug discovery into pure software engineering, their essay focuses on where pharmaceutical R&D actually breaks—and why closing the experimental wet-lab loop is the decisive bottleneck.

When you spend your days working with noisy human genomics, multi-omic cohorts, and translational failure modes, juxtaposing that "VC lens" against the realities of experimental biology illuminates both halves of the problem. Below is my breakdown of what the stage-gate math actually shows, where the multi-scale model stack stands at the end of 2026, and what it will take for AI-engineered therapeutics to prove themselves in humans.

---

## The Phase II Bottleneck: Why 6.5 → 4.7 Is the Metric That Matters

Generalist tech commentary around AI drug discovery tends to fixate on _in silico_ throughput: how many millions of candidate structures a model folds or samples over a weekend. Portfolio biostatisticians look instead at the survival denominator across clinical stage-gates.

Across the 20 largest pharmaceutical companies, bringing a single new medicine to market takes **10 to 15 years**, averages **\$2.67 billion** (~\$2.7 billion) in fully capitalized cost ([Deloitte, 2025](https://www.deloitte.com/uk/en/about/press-room/weight-loss-drugs-boom-drives-pharma-r-and-d-returns.html)), and faces a **>90% clinical failure rate**—just **7.9%** of candidates entering Phase I reach regulatory approval ([BIO, Informa Pharma Intelligence & QLS Advisors, 2021](https://www.bio.org/clinical-development-success-rates-and-contributing-factors-2011-2020)). Macro-level productivity has followed **Eroom's Law** (Moore's Law spelled backward): even with global prescription spend reaching roughly **\$1.7 trillion** in 2025 ([IQVIA, 2026](https://www.iqvia.com/da/blogs/2026/03/iqvia-early-bird-2025-revealed)) and annual pharma R&D spend hitting **\$290 billion** ([Evaluate, 2025](https://citeline.turtl.co/story/world-preview-2025/page/6)), inflation-adjusted approvals per billion dollars of R&D have halved roughly every nine years since 1950 ([Scannell et al., 2012](https://doi.org/10.1038/nrd3681)).

Why hasn't cheaper compute bent that curve yet? Look at where capital is actually consumed. In [Paul et al. (2010)](https://doi.org/10.1038/nrd3078), **38%** of capitalized cost per approved drug sits prior to candidate nomination—led by lead optimization at 23% (\$414M)—while **62%** sits _after_ nomination across preclinical toxicology and Phase I–III trials.

![Dawn Capital Figure 2: Capitalised cost per approved drug across discovery (38%) and development (62%), based on Paul et al. (2010)](/figures/2026-12-18-can-ai-really-generate-medicines-like-code/dawn-fig02-capitalised-cost.jpg)

_Figure 1 (Dawn Capital Fig. 02): Capitalized cost per approved drug by stage (38% pre-nomination discovery vs. 62% post-nomination development). Source: [Bankiya, Guariglia & Tsylnitska, Dawn Capital (Dec 17, 2026)](https://www.dawncapital.com/content-hub/the-future-of-ai-is-biology/), adapted from [Paul et al. (2010), Nature Reviews Drug Discovery](https://doi.org/10.1038/nrd3078)._

The catch is temporal lag: the liabilities that destroy a program in the expensive 62% are locked in during the initial 38%. Post-target selection, discovery teams can spend **up to 5 years** in multi-parameter lead-optimization "whack-a-mole"—iteratively tuning affinity, selectivity, solubility, stability, developability, and toxicity, where rescuing one parameter routinely degrades another. Whatever compromises are tolerated at candidate nomination surface years later in the clinic, where **lack of efficacy drives up to 50%** of failures and **unmanageable toxicity around 30%** ([Sun et al., 2022](https://doi.org/10.1016/j.apsb.2022.02.002)).

Track 100 Phase I entries across the **BIO, Informa, and QLS (2011–2020)** progression funnel (Dawn Capital `Fig. 03`): 52% reach Phase II (52 programs), **29%** survive Phase II into Phase III (15 programs), 58% of Phase III assets reach filing (8.7 programs), and 91% of filings win approval (7.9 drugs). Conditioning on Phase II entry:

$$
P(\text{Approval} \mid \text{Phase II Entry}) = 0.29 \times 0.58 \times 0.91 = 0.1531 \implies \frac{1}{0.1531} \approx 6.53\text{ candidates}
$$

Now lift Phase II survival from **29% to 40%** while keeping Phase III (58%) and regulatory approval (91%) fixed:

$$
P'(\text{Approval} \mid \text{Phase II Entry}) = 0.40 \times 0.58 \times 0.91 = 0.2111 \implies \frac{1}{0.2111} \approx 4.74\text{ candidates}
$$

That 11-point shift reduces required Phase II entries per approval from **~6.5 to ~4.7**—a **27.5% reduction** (over 25% fewer costly late-stage programs carried per approved medicine). As **Simon Romanski**, Founder of [Atlas Bio](https://atlas.bio/), puts it:

> _"Phase 2 is the real bottleneck. A lot of people spend their entire career working on drugs which never make it to approval."_
> — **Simon Romanski**, Founder, Atlas Bio (cited in [Dawn Capital, Dec 2026](https://www.dawncapital.com/content-hub/the-future-of-ai-is-biology/))

![Dawn Capital Figure 3: Clinical trial progression out of 100 Phase I entries, showing the 29% Phase II bottleneck, based on BIO, Informa & QLS (2021)](/figures/2026-12-18-can-ai-really-generate-medicines-like-code/dawn-fig03-clinical-funnel.jpg)

_Figure 2 (Dawn Capital Fig. 03): Clinical progression across 100 Phase I programs (2011–2020), illustrating the 29% Phase II efficacy cliff. Source: [Bankiya, Guariglia & Tsylnitska, Dawn Capital (Dec 17, 2026)](https://www.dawncapital.com/content-hub/the-future-of-ai-is-biology/); data from [BIO, Informa Pharma Intelligence & QLS Advisors (2021)](https://www.bio.org/clinical-development-success-rates-and-contributing-factors-2011-2020)._

![DataBeauty Quantitative Callout 01: Horizontal comparison chart showing ~6.5 vs ~4.7 Phase II candidates per approved drug](/figures/2026-12-18-can-ai-really-generate-medicines-like-code/spec1-phase2-attrition-shift.svg)

_Figure 3: Quantitative decomposition of the 6.5 → 4.7 Phase II attrition shift derived from Dawn Capital (Dec 2026) and BIO/Informa/QLS (2021)._

<details markdown="1">
<summary><strong>View Graphic Specification — Chart Spec 1 (Phase II Attrition Shift)</strong></summary>

```yaml
[CHART/DIAGRAM SPEC 1 — Horizontal Phase II Attrition Comparison Bar Chart]
Type: Paired horizontal stacked bar chart (static SVG or interactive ECharts/Vega-Lite)
Dimensions & Scale: 960×470 px; continuous X-axis from 0 to 7.0 Phase II entries per 1.0 approval
Series 1 (Current Baseline, 29% Phase II transition):
  - Approved segment: 1.00 drug (deep navy #23395B)
  - Attrited burden: 5.53 failed late-stage programs (muted sand #D8B394) -> Total = 6.53 (~6.5)
Series 2 (AI-Prioritized Scenario, 40% Phase II transition):
  - Approved segment: 1.00 drug (deep navy #23395B)
  - Attrited burden: 3.74 failed late-stage programs (terracotta #E39A6E) -> Total = 4.74 (~4.7)
Annotation: Horizontal delta bracket from 4.74 to 6.53 labeled "−1.8 Phase II entries (−27.5% / >25% fewer late-stage programs per approval)"
Citation Footer: Dawn Capital (Dec 17, 2026); BIO, Informa Pharma Intelligence & QLS Advisors (2021).
```

</details>

Through a venture lens, this equation is the economic engine for the entire sector: shrinking late-stage attrition unlocks billions in R&D capital for additional shots on goal. Through a computational biology lens, it immediately forces a sharper question: _which biological errors are today's foundation models actually equipped to catch before Phase II?_

---

## 1. The Multi-Scale Illusion vs. Reality: Sequence → Multi-Omics → Pathology

AlphaFold's 2020 breakthrough—scaling structural coverage from fewer than 200,000 experimental PDB entries to 200 million predicted structures in under two years and earning Demis Hassabis and John Jumper the 2024 Nobel Prize in Chemistry—solved static fold prediction from sequence. It did not solve disease causation. Out of roughly **18,500 known diseases**, only around **4,000 (~22%)** have an approved therapy ([Every Cure, 2024](https://audaciousproject.org/grantees/every-cure)), and roughly **half of human proteins** still lack an established biological function ([Chemistry World, 2023](https://www.chemistryworld.com/feature/shedding-light-on-the-dark-proteome/2500392.article)).

What has genuinely shifted since 2024 is that generative architectures crossed from _structure prediction_ into _de novo molecular design_, while newer foundation models expanded upward from isolated sequences into cellular perturbation, tissue-level multi-omics, and spatial pathology.

![Dawn Capital Figure 1: The AI for Biology Stack across Asset Owners, Agents & Workflow, Foundation Models, and Data & Wet-Lab Infrastructure](/figures/2026-12-18-can-ai-really-generate-medicines-like-code/dawn-fig01-ai-biology-stack.jpg)

_Figure 4 (Dawn Capital Fig. 01): "The AI for Biology Stack," mapping asset owners, agentic workflows, scale-specific foundation models, and wet-lab data infrastructure. Source: [Bankiya, Guariglia & Tsylnitska, Dawn Capital (Dec 17, 2026)](https://www.dawncapital.com/content-hub/the-future-of-ai-is-biology/)._

Looking across Dawn Capital's stack taxonomy, it helps to separate these foundation-model families by the specific clinical failure mode each scale can—and cannot—address:

| Biological Scale                        | Representative Models & Teams (Dawn Capital, Dec 2026)                                                                                                    | Pipeline Lever                                                                                                             | Analytical Reality Check                                                                                                                          |
| :-------------------------------------- | :-------------------------------------------------------------------------------------------------------------------------------------------------------- | :------------------------------------------------------------------------------------------------------------------------- | :------------------------------------------------------------------------------------------------------------------------------------------------ |
| **Molecular (Proteins & Chemistry)**    | **Chai**, **Boltz**, **Latent Labs**, **Cradle**, **Profluent** (_de novo_ antibodies, peptides, enzymes); **Isomorphic**, **Insilico** (small molecules) | Compresses up-to-5-year lead optimization via joint multi-property conditioning (affinity, developability, immunogenicity) | Eliminates _molecular engineering_ compromises, but a picomolar binder against a non-causal target still fails Phase II efficacy                  |
| **Genomic & Single-Cell Perturbation**  | **Arc Institute** (**Evo 2**; virtual cell trained on 270M cells); **Chan Zuckerberg Biohub** (\$500M commitment to predictive cell models)               | Maps sequence syntax and transcriptional perturbation states                                                               | Public single-cell corpora remain heavily skewed toward observational atlases rather than standardized interventional perturbations               |
| **Tissue Gene Expression & Multi-Omic** | **Atlas Bio**, **Meta-Flux**                                                                                                                              | Models pathway dynamics and drug responses across human tissues prior to clinical entry                                    | Directly targets the ~50% efficacy failure rate—provided training cohorts capture patient genetic and ancestral heterogeneity                     |
| **Whole-Slide Pathology**               | **Bioptimus**, **Owkin**, and **AstraZeneca's** acquisition of **Modella AI**                                                                             | Links spatial histology and microenvironment phenotypes directly to clinical endpoints                                     | Closest representation to real trial pathology, which explains why AstraZeneca moved to acquire Modella AI rather than merely license an endpoint |

Capital and frontier AI labs have poured into every tier of this stack over the past 13 months: **Isomorphic** raised \$5 billion at a reported \$50 billion valuation; **Chai** closed a \$400 million Series C at a \$3.8 billion valuation with **Eli Lilly** and **Pfizer**; **Lila Sciences** raised a \$350 million Series A for autonomous labs; **Anthropic** acquired **Coefficient Bio** for a reported \$400 million; and **OpenAI** acquired **Orchestra Bio**.

In practice, however, the gap between molecular validity and Phase II survival almost always sits _between_ rows of that table. Designing a clean _de novo_ antibody—widely dismissed by incumbent pharma as impossible as recently as 2024—solves bad chemistry. Moving Phase II from 29% to 40% also demands getting tissue-level target causality and patient stratification right before the first cohort is dosed.

---

## 2. Why LLMs Are a Misleading Analogy: Harnesses vs. Internalized Constraints

One reason Dawn Capital's framing holds up under technical scrutiny is that it explicitly rejects the **LLM wrapper playbook** that still dominates software investing.

In language and code, token prompting acts as a universal interface. Third-party companies routinely build high-value products as external "harnesses"—prompt routers, retrieval layers, and agentic verification loops—around a frozen base model trained by someone else. If an LLM emits broken code, a deterministic compiler or test suite flags it in milliseconds.

Biology offers neither a universal prompt interface nor a millisecond compiler. You cannot wrap an unconstrained sequence model in an orchestration harness and prompt it for simultaneously optimal binding affinity, solubility, thermal stability, manufacturability, and low immunogenicity. Those properties are coupled through 3D structural physics, electrostatics, and conformational dynamics. Unless physical symmetries and multi-objective controls are baked directly into the model architecture, training losses, and sampling distributions, post-hoc filtering simply recreates the 5-year "whack-a-mole" failure mode _in silico_.

**Gabriele Corso**, Co-founder of [Boltz](https://www.boltz.bio/), states this architectural constraint directly:

> _"With language, companies build products as harnesses. With these models it's not as easy, you actually need to build the controls into the models themselves."_
> — **Gabriele Corso**, Co-founder, Boltz (cited in [Dawn Capital, Dec 2026](https://www.dawncapital.com/content-hub/the-future-of-ai-is-biology/))

The market implication is direct: **in computational biology, the model builder owns the application layer**. There is very little room for thin workflow middleware sitting between a frontier biological generator and a drug program, because building the steerable control interface _is_ training the model.

---

## 3. Wet Labs as Compute: Closed-Loop Latency and Ground-Truth Infrastructure

Even when physical controls are internalized inside the model, active learning hits a hard dynamical bottleneck: **wet-lab latency**.

In Dawn Capital's six-stage closed loop (_Brief → Design → Select → Test → Learn → Plan_), generative models can sample and score thousands of binder designs on GPUs in hours. Traditional contract research organizations (CROs), by contrast, routinely take **months** to execute assays and still return results as **static PDFs**. You cannot run tight Bayesian or gradient optimization rounds over a quarter-long PDF turnaround:

$$
T_{\text{cycle}} = T_{\text{GPU}}\;(\text{hours}) + T_{\text{WetLab}}\;(\text{days to months}) \approx T_{\text{WetLab}}
$$

![Dawn Capital Figure 5: The six-stage design-test-learn closed experimental loop](/figures/2026-12-18-can-ai-really-generate-medicines-like-code/dawn-fig05-design-test-learn-loop.jpg)

_Figure 5 (Dawn Capital Fig. 05): The agentic design-test-learn closed loop ("Faster loop, better judgement"). Source: [Bankiya, Guariglia & Tsylnitska, Dawn Capital (Dec 17, 2026)](https://www.dawncapital.com/content-hub/the-future-of-ai-is-biology/)._

**Mostafa ElSayed**, Co-founder of [Substrate Bio](https://substratebio.ai/), captures why physical experimentation is inseparable from model inference:

> _"In biology, inference doesn't just run on GPUs, it runs on experimental ground truth from the wet lab."_
> — **Mostafa ElSayed**, Co-founder, Substrate Bio (cited in [Dawn Capital, Dec 2026](https://www.dawncapital.com/content-hub/the-future-of-ai-is-biology/))

Programmable wet labs—automated facilities that accept molecular specifications through an API and return structured assay readouts in **days**—compress $$T_{\text{WetLab}}$$ by an order of magnitude. Here, the VC lens adds a genuinely useful market distinction: whereas investors traditionally categorize wet-lab providers as low-margin CRO services, Dawn views programmable lab capacity as **capacity-constrained infrastructure**—analogous to neocloud GPU clusters, likely to be reserved via **forward commitments** and **financed with debt**.

> **My Personal "In Practice" Rule**
> Compressing assay turnaround from months to days is transformative for active learning, _provided_ automated labs treat experimental metadata and QC with the same rigor as throughput. Living cellular assays remain noisy and stateful: passage drift, donor genetic background, reagent lots, and plate effects do not disappear just because a robot pipetted the well. Without strict randomization and provenance schemas, a 10× faster wet-lab loop can easily teach a foundation model to overfit technical batch structure 10× faster.

![DataBeauty Architectural Callout 02: Clockwise closed-loop diagram contrasting GPU compute clock in hours against wet-lab and clinical ground-truth clock in days to months](/figures/2026-12-18-can-ai-really-generate-medicines-like-code/spec2-gpu-vs-wetlab-control-loop.svg)

_Figure 6: Closed-loop control schematic contrasting internalized generative design on the GPU clock (~hours) with capacity-constrained wet-lab and clinical ground truth (days–months)._

<details markdown="1">
<summary><strong>View Graphic Specification — Diagram Spec 2 (Closed-Loop Latency Asymmetry)</strong></summary>

```yaml
[CHART/DIAGRAM SPEC 2 — Minimal Closed-Loop Control & Latency Asymmetry Diagram]
Type: Two-domain clockwise feedback schematic (static SVG or interactive HTML/D3 diagram)
Dimensions: 960×480 px split into Left Hemisphere ("In Silico Domain · GPU Clock [~Hours]") and Right Hemisphere ("Wet-Lab & Clinical Domain [Days–Months]")
Clockwise Nodes:
  1. Constrained Generative Design (Top-Left): Internalized weights/controls for binding, solubility, low immunogenicity; 10³–10⁴ designs ranked (no prompt harness)
  2. Programmable Wet-Lab Compute (Top-Right): API-driven robotic assays returning structured readouts in days (replacing month-scale PDF CROs); capacity-constrained infrastructure
  3. Experimental & Pharma Ground Truth (Bottom-Right): Noisy living-cell readouts + non-fungible live pharma preclinical/clinical failure feedback
  4. Weight Update & Active Planning (Bottom-Left): Empirical posterior update + multi-omic tissue efficacy priors selecting highest-information Round t+1 batch
Cross-Domain Edges: Top arrow "API Dispatch (Candidate specs)" -> Bottom return arrow "Ground Truth (Empirical readout)"
Governing Equation Badge: T_cycle = T_GPU (hrs) + T_WetLab (days–mos) ≈ T_WetLab
Citation Footer: Dawn Capital (Dec 17, 2026); Corso (Boltz) & ElSayed (Substrate Bio).
```

</details>

---

## Closing Caveat: Hybrid Talent Scarcity, Pharma Feedback, and What Clinical Proof Still Demands

If compute, capital, and automated assay throughput are all scaling, what separates durable winners from well-funded noise? Three structural constraints stand out:

1. **CRO data is fungible; pharma failure distributions are not.** Anyone with a budget can pay to screen binding panels, making bought assay data fungible over time. What cannot be bought off the shelf is longitudinal feedback from live pharmaceutical programs—which molecules stalled in primate toxicology, which provoked antidrug antibodies, and which died over formulation or commercial constraints. Because **62%** of drug cost and operational machinery sits in trials, manufacturing, and regulatory execution, lean agent-native biotechs have little reason to rebuild Big Pharma from scratch. Plugging into pharma pipelines captures non-fungible translational feedback, while pharma willingly works with multiple frontier engines at once (**Eli Lilly** already partners with both **Chai** and **Isomorphic** alongside its internal **TuneLab** platform).
2. **Bilingual talent is scarcer than H100s.** Globally, only **a few hundred specialists** have both shipped frontier ML architectures and mastered biophysical protein binder design. That talent concentrates where loop velocity from mathematical hypothesis to experimental readout is fastest—favoring nimble, agent-native "neo labs" that plug into pharma's clinical engine rather than slow internal bureaucracy.
3. **The _de novo_ clinical scoreboard is still blank.** Despite multibillion-dollar valuations, nobody has won human clinical proof yet. Today's furthest-advanced AI-engineered antibodies in the clinic—led by **Generate:Biomedicines' GB-0895**, the first to enter Phase 3 trials ([Generate:Biomedicines, 2025](https://www.prnewswire.com/apac/news-releases/generatebiomedicines-to-initiate-global-phase-3-studies-of-gb-0895-a-long-acting-anti-tslp-antibody-for-severe-asthma-engineered-with-ai-302628300.html))—are **AI-optimized versions of existing molecules** (GB-0895 was tuned from **Amgen's Tezspire**). Improving a clinically de-risked scaffold is meaningful engineering, but the real watershed test—taking a molecule designed _de novo_ from scratch against an unvalidated target and clearing Phase II patient efficacy—remains wide open.

Can AI eventually generate medicines at the pace of code? Only to the extent that our closed loops run through living experimental ground truth rather than around it. Until a cohort of truly _de novo_, multi-scale-selected candidates pushes Phase II survival decisively past 29%, GPU loss curves remain hypotheses—and human clinical trials remain the only compiler that counts.

---

_What is your read: will multi-omic tissue models or high-throughput programmable wet labs do more to move the 29% Phase II survival rate over the next five years? Let's discuss in the comments below!_

---

## References & Source Attributions

1. **Primary Essay & Figures Reviewed:** Shamillah Bankiya, Andrea Guariglia, and Alex Tsylnitska, [_"The future of AI is biology"_](https://www.dawncapital.com/content-hub/the-future-of-ai-is-biology/), **Dawn Capital** (_Perspectives · Market Pulse_), December 17, 2026. Figures 1, 2, 4, and 5 reproduce Dawn Capital `Fig. 02`, `Fig. 03`, `Fig. 01`, and `Fig. 05`, respectively, with full attribution; Dawn Capital's original article includes no separate figures for Winning Traits `[2]`, `[3]`, or `[4]`.
2. **Quoted Practitioners (via Dawn Capital, Dec 17, 2026):**
   - **Simon Romanski**, Founder, [Atlas Bio](https://atlas.bio/).
   - **Gabriele Corso**, Co-founder, [Boltz](https://www.boltz.bio/).
   - **Mostafa ElSayed**, Co-founder, [Substrate Bio](https://substratebio.ai/).
3. **Clinical Stage-Gate Success Rates (2011–2020):** BIO, Informa Pharma Intelligence, and QLS Advisors (2021), [_Clinical Development Success Rates and Contributing Factors 2011–2020_](https://www.bio.org/clinical-development-success-rates-and-contributing-factors-2011-2020).
4. **Capitalized Discovery vs. Development Cost Split:** Steven M. Paul et al. (2010), _"How to improve R&D productivity: the pharmaceutical industry's grand challenge"_, _Nature Reviews Drug Discovery_, 9, 203–214, [`doi:10.1038/nrd3078`](https://doi.org/10.1038/nrd3078).
5. **Clinical Trial Failure Drivers (Efficacy & Toxicity):** Duxin Sun et al. (2022), _"Why 90% of clinical drug development fails and how to improve it?"_, _Acta Pharmaceutica Sinica B_, 12(7), 3049–3062, [`doi:10.1016/j.apsb.2022.02.002`](https://doi.org/10.1016/j.apsb.2022.02.002).
6. **Eroom's Law & Long-Run R&D Efficiency:** Jack W. Scannell et al. (2012), _"Diagnosing the decline in pharmaceutical R&D efficiency"_, _Nature Reviews Drug Discovery_, 11, 191–200, [`doi:10.1038/nrd3681`](https://doi.org/10.1038/nrd3681).
7. **Pharma R&D Cost & Market Spend Benchmarks:** [Deloitte (2025)](https://www.deloitte.com/uk/en/about/press-room/weight-loss-drugs-boom-drives-pharma-r-and-d-returns.html) (\$2.67bn average cost per approved drug across top-20 drugmakers); [IQVIA (2026)](https://www.iqvia.com/da/blogs/2026/03/iqvia-early-bird-2025-revealed) (\$1.7tn global prescription spend in 2025); [Evaluate / Citeline (2025)](https://citeline.turtl.co/story/world-preview-2025/page/6) (\$290bn annual pharma R&D spend).
8. **Disease Burden, Proteome Coverage & Clinical Benchmarks Cited in Source:** [Every Cure (2024)](https://audaciousproject.org/grantees/every-cure) (~4,000 of ~18,500 known diseases treated); [Chemistry World (2023)](https://www.chemistryworld.com/feature/shedding-light-on-the-dark-proteome/2500392.article) (uncharacterized human proteome); [DeepMind (2022)](https://deepmind.google/discover/blog/alphafold-reveals-the-structure-of-the-protein-universe/); [Arc Institute virtual cell (BioPharmaTrend, 2026)](https://www.biopharmatrend.com/news/arc-institute-releases-its-first-virtual-cell-model-trained-on-270-million-cells-1302/); [Biohub \$500M initiative (GenomeWeb, 2026)](https://www.genomeweb.com/business-news/biohub-commits-500m-global-initiative-building-ai-based-predictive-cell-models); [AstraZeneca / Modella AI (BioPharmaTrend, 2026)](https://www.biopharmatrend.com/news/astrazeneca-acquires-modella-ai-to-integrate-foundation-models-into-global-oncology-rd-1463/); [Generate:Biomedicines GB-0895 Phase 3 announcement (2025)](https://www.prnewswire.com/apac/news-releases/generatebiomedicines-to-initiate-global-phase-3-studies-of-gb-0895-a-long-acting-anti-tslp-antibody-for-severe-asthma-engineered-with-ai-302628300.html).
