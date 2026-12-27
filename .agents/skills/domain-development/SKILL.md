---
name: lisa-noise-domain-development
description: Develop and qualify LISA-Noise interfaces and domain functionality.
---

# Domain development

LISA instrumental noise models, spectral densities, correlations and simulation interfaces.

Read SPECIFICATIONS.md and ARCHITECTURE.md. Identify the interface and fixture affected by the task, implement the smallest complete change, test valid inputs and invalid boundaries, then document numerical or resource evidence when relevant. Run the repository checks in AGENTS.md.

## Domain workflow

Own link-level instrumental noise, correlation scenarios and noise realizations, not TDI delay composition or inference. Expose cross-spectral matrices with explicit labels and units.

Use the implementation checkpoint in TODO.md and its acceptance evidence in DEV_PLAN.md. Establish a minimal independent fixture, then implement the selected capability. For computational changes, measure precision, memory and runtime on representative inputs. Keep documentation and test status synchronized.
