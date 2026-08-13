# Cover Letter

**Dear Editor, PLOS Computational Biology**

We are pleased to submit our manuscript entitled **"Catalytic incompatibility of the HDAC2-NRF2 complex"** for consideration in PLOS Computational Biology. This manuscript is submitted on behalf of the corresponding author, Dr. Xinhe Huang.

## The Problem

Whether HDAC2 suppresses NRF2 through direct catalytic deacetylation or indirect epigenetic regulation has remained unresolved for over a decade. This distinction has direct therapeutic implications: if HDAC2 directly deacetylates NRF2, HDAC2 inhibitors would restore NRF2 function at two levels (transcriptional derepression and preservation of acetylation-dependent DNA binding); if the interaction is non-catalytic, only the epigenetic mechanism is pharmacologically addressable. Despite extensive co-immunoprecipitation evidence of physical interaction, no study has quantitatively assessed whether the binding interface positions catalytic residues within the geometric tolerances required for deacetylation chemistry.

## The Contribution

We introduce the concept of **catalytic incompatibility**: a protein-protein binding event that is structurally real but enzymatically inert because the binding interface fails to position catalytic residues for chemistry. Using a convergent four-tier enhanced sampling framework—conventional MD, steered MD, relaxation MD, and umbrella sampling with WHAM—we demonstrate that:

1. The catalytic residue H179 never approaches within 5Å of acetyl-lysine K506 over 200 ns of equilibrium dynamics (mean 11.11±1.48Å, minimum 7.06Å).
2. Forced proximity collapses within picoseconds upon release of external force.
3. A 9.59 kcal/mol free energy barrier at the catalytic threshold (95% CI: 7.2–12.8 kcal/mol) yields a Boltzmann probability of 1.03×10⁻⁷, rendering catalytic conformations thermodynamically precluded.

These results are further supported by a multi-model docking analysis revealing a "constraint paradox": enforcing catalytic residue proximity improves one model's interface quality while degrading another's, demonstrating that no consensus catalytic geometry exists across independent prediction architectures.

## Why PLOS Computational Biology

This work sits at the intersection of computational biophysics and translational neuroscience, making PLOS Computational Biology an ideal venue for three reasons. First, the study is purely computational yet generates specific, falsifiable experimental predictions (Kd estimation, H179A mutagenesis, acetyl-lysine-specific antibody assays), aligning with PLOS CB's emphasis on computational studies that advance biological understanding. Second, the convergent four-tier framework is generalizable beyond HDAC2-NRF2 and addresses a pervasive problem—conflation of binding with catalysis—that affects interpretation of protein-protein interaction data across biology. Third, the rigorous uncertainty quantification (95% CI on the PMF, mode-mean discrepancy analysis, constraint parameter validation) reflects the statistical and methodological standards PLOS CB champions.

## Novelty and Broad Impact

The catalytic incompatibility concept addresses a gap that structure prediction tools alone cannot fill: AlphaFold and related methods predict binding interfaces but cannot assess whether those interfaces support catalysis. As AI-based protein structure prediction becomes routine, the need to distinguish binding from catalysis will grow. Our framework provides a principled, quantitative protocol for making this distinction. The therapeutic implications are equally concrete: by eliminating the direct deacetylation mechanism, our results clarify that HDAC2 inhibitors in neurodegeneration should be evaluated solely for epigenetic derepression of NFE2L2, recalibrating expectations for clinical trial outcomes.

## Data Availability

All computational analysis scripts, simulation parameters, and processed data are publicly available at GitHub (https://github.com/kCan025/HDAC2-NRF2-energy-barrier) and archived at Zenodo (DOI: 10.5281/zenodo.21913535). Raw MD trajectories are available from the corresponding author upon reasonable request.

## Declarations

We confirm that this manuscript has not been published elsewhere and is not under consideration by another journal. All authors have approved the manuscript and agree with its submission to PLOS Computational Biology. **The authors declare no competing interests.**

## Suggested Reviewers

1. **Dr. David Christianson** (University of Pennsylvania; davidc@pobox.upenn.edu) — Expert in HDAC structure, mechanism, and catalysis. Recommended based on his foundational work on zinc-dependent HDAC active site geometry (Christianson 2026, Annu Rev Biochem), which directly informs the catalytic framework of our study.
2. **Dr. Benoît Roux** (University of Chicago; roux@uchicago.edu) — Expert in free energy calculations and umbrella sampling methodology; developer of foundational PMF theory cited in our work.
3. **Dr. Pietro Cioni** (Consiglio Nazionale delle Ricerche, Italy; pietro.cioni@cnr.it) — Expert in protein-protein interactions and computational approaches to binding energetics in neurodegenerative disease contexts.
4. **Dr. David Baker** (University of Washington; dabaker@uw.edu) — Pioneer in computational protein structure prediction and design (RoseTTAFold, Rosetta). Recommended for his deep expertise in evaluating the reliability of AI-based protein complex models and the constraint-based validation approach discussed in our manuscript.

Thank you for considering our manuscript. We look forward to your response.

Sincerely,

**Dr. Xinhe Huang**  
Corresponding Author  
Department of Biology, Georgia State University  
Email: xhuang@gsu.edu  
Phone: +1-404-413-5300
