# Decisions for the authors

Nothing here is decided. Each entry says what is known, what is recommended and why; the authors write the decision, the date and who took it into the last table. What is said of third parties was read in search results on 1 January 2027, because the pages themselves could not be opened from the environment this was written in: **open each page before relying on a line**.

## 1. What kind of paper

Recommended: one full paper on design, verification and performance, posted to arXiv and sent to one journal. The draft is written for that. A short note for the *Journal of Open Source Software* (JOSS) can follow: it is a different text, and what JOSS reviews is the repository.

## 2. Venue after arXiv

| Venue | What was found | To be checked |
| --- | --- | --- |
| JOSS | Wants at least six months of public history, evidence of use in research, and 750 to 1,750 words in required sections, one of which is a disclosure of AI use that names the tools and their versions, says what they were used for, and affirms that people reviewed the work and took the design decisions. | Its guide at joss.readthedocs.io. Whether a repository written largely with agents is in scope: ask the editors before writing. |
| *SoftwareX* | A short article on its template; the code must be free; open access with a charge, for which only a third party gave a figure (USD 760). | The length limit, the charge, the policy on preprints and on AI. |
| *ACM Transactions on Mathematical Software* | All ACM journals have been open access since 1 January 2026, with a charge unless an author's institution takes part in ACM Open. Use of AI in the research is described in the methods; help with writing no longer has to be declared. | Length, template, and whether the charge applies to the authors. |
| *Engineering with Computers*, *Advances in Engineering Software*, *Computer Physics Communications* | Nothing was read. | Everything. |

Recommended: *Transactions on Mathematical Software* if an author's institution covers the charge, otherwise *SoftwareX*.

## 3. arXiv

- Primary category `cs.MS`; cross-lists `cs.CE` and `cs.CG`.
- **Endorsement, to start with.** Since 21 January 2026 a first-time submitter needs an institutional address *and* an earlier accepted paper in the endorsement domain, or the personal endorsement of an established author. Find out now what the submitting account needs.
- Abstract of at most 1,920 characters, in plain ASCII. Authors must report significant use of generative AI, and a tool cannot be an author.
- Since November 2025 arXiv runs BibTeX itself, on TeX Live 2025 by default (2023 is offered). The tarball still carries the `.bbl`.

## 4. Authors

- `CITATION.cff` names five people. Who of them, and who else, is an author of *this* text is theirs to say, in writing.
- Nico Schlömer wrote meshio. Whether to be an author, or to be cited and acknowledged, is for Nico Schlömer to choose. The same question goes to the contributors of meshlane.
- Needed from each author: name as printed, affiliation, ORCID, consent with its date. Needed once: order, corresponding author, funding, competing interests.

Until then the draft says "The meshio++ authors".

## 5. Disclosure of AI assistance

The commit history shows that much of the code and documentation, and the first draft of this manuscript, was written with coding agents. Every venue above asks for some statement. A proposal, to be corrected by the people who know what was done:

> Large parts of the source code, the tests and the documentation of meshio++, and the first draft of this article, were written with AI coding agents *[name the tools and versions]* under the direction of the authors, who chose the design, reviewed the changes and are responsible for the content. The commit history of the repository records where an agent took part. The measurements were made by the scripts in the repository.

Only what is true of the authors' review may stay in it. The short form is in `sections/12_statements.tex`.

## 6. Licence and place

Recommended: CC BY 4.0 for the text and the figures, in this directory, outside the source distribution, the documentation site and the code scans (the last three are done). `paper/` has no licence file until the authors agree.

## 7. The version described

Recommended: the release that follows the last change the authors want in the paper. Then:

1. write it in `experiments/VERSION`, renew `requirements/paper.txt`, and run tiers S and M (and L if the machine allows) on a machine the authors can name;
2. `python tools/gen_paper_numbers.py --at vX.Y.Z`, which counts in that tag's tree, and set the `paper` job's check to the same tag;
3. read section 8 against the new tables.

The draft counts in the current tree and measures release 23.1.1.

## Taken

| Decision | Date | By |
| --- | --- | --- |
| | | |

## Consents

| Name | As | Date |
| --- | --- | --- |
| | | |
