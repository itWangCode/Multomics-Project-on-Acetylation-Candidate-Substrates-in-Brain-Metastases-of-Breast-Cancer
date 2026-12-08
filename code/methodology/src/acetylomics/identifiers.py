"""Explicit unresolved identifiers: never guess between biologically different genes."""
PRIOR_EXCLUSIONS = {
    "TAZ": "Ambiguous historical symbol: WWTR1 coactivator versus TAFAZZIN/tafazzin; supplement lacks stable gene ID"
}


def active_prior(genes, exclusions=None):
    excluded = PRIOR_EXCLUSIONS if exclusions is None else exclusions
    original = list(dict.fromkeys(str(g).strip() for g in genes if str(g).strip()))
    return [g for g in original if g not in excluded]
