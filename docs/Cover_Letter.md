August 12, 2026

Cover Letter for "Catalytic Incompatibility of the HDAC2-NRF2 Complex"

Dear Editors,

On behalf of my co-authors, I am pleased to submit our manuscript entitled "Catalytic incompatibility of the HDAC2-NRF2 complex" for consideration by PLOS Computational Biology.

Whether HDAC2 suppresses the transcription factor NRF2 through direct catalytic deacetylation or solely through epigenetic repression of its gene has remained unresolved for over a decade, despite extensive evidence that the two proteins physically interact. This distinction matters clinically: it determines whether HDAC2 inhibitors, currently explored in ALS, Alzheimer's, and Parkinson's disease, can restore NRF2 function at both the transcriptional and post-translational level, or only at the transcriptional level. No prior study has quantitatively tested whether the HDAC2-NRF2 binding interface actually positions catalytic residues within the geometric tolerances that deacetylation chemistry requires.

We address this gap by introducing catalytic incompatibility — a binding event that is structurally real but enzymatically inert because the interface cannot position catalytic residues for chemistry — and by developing a staged computational strategy to test for it. Combining ChIP-seq, cross-disease co-expression analysis, four independent docking architectures, and a four-tier enhanced sampling protocol (conventional MD, steered MD, relaxation MD, and umbrella sampling with WHAM), we show that the catalytic histidine H179 never approaches within 5 Å of the acetyl-lysine substrate over 200 ns of unbiased dynamics, that forced proximity collapses within picoseconds once released, and that a 9.59 kcal/mol free energy barrier renders the catalytic geometry thermodynamically inaccessible (Boltzmann probability 1.03×10⁻⁷). Together, these convergent, independent lines of evidence indicate that HDAC2 suppresses NRF2 exclusively through non-catalytic mechanisms.

We believe this study will interest PLOS Computational Biology's readership for two reasons. First, it resolves a specific, long-standing mechanistic question with direct therapeutic consequences for neurodegenerative disease. Second, the staged sampling strategy we describe offers other computational biologists a general, reusable protocol for distinguishing binding from catalysis — a distinction that AI-based structure prediction tools identify interfaces for but cannot themselves resolve, and one that is frequently conflated across the protein-protein interaction literature. We outline falsifiable experimental predictions (H179A mutagenesis, binding affinity measurement, and acetylation-state assays) that can directly test our conclusions.

This manuscript has not been published elsewhere and is not under consideration by another journal. All authors have approved its submission, and we declare no competing interests.

We suggest the following reviewers: Dr. David Christianson (University of Pennsylvania), an authority on HDAC catalytic mechanism and zinc-dependent active-site geometry; Dr. Benoît Roux (University of Chicago), a developer of free-energy and umbrella-sampling methodology; Dr. Pietro Cioni (CNR, Italy), an expert in computational protein-protein binding energetics in neurodegenerative disease; and Dr. David Baker (University of Washington), for his expertise evaluating the reliability of AI-predicted protein complexes.

Thank you for considering our manuscript.

Sincerely,

Xinhe Huang, Ph.D.

Corresponding Author

School of Life Science and Engineering, Southwest Jiaotong University, Chengdu 610031, China

Email: Xinhehuang@swjtu.edu.cn
