"""Four separately reported alkali mechanism modules and their coordinator.

M1 deamidation / isomerization, M2 backbone cleavage / hydrolysis, M3 beta-elimination /
racemization and M4 crosslinking / oxidation. The model baselines named M1 to M3 in the
training code are a different namespace.
"""

from .coordinator import MODULES, score_construct, summarize

__all__ = ["MODULES", "score_construct", "summarize"]
