"""Match the organism names of metadata to the species of the species table.

Matching runs against every species of the table, whatever the scope, so that a known species
outside the scope can be told from a name that no species has.
"""

import polars as pl

# Why a name has no species.
NOT_IN_TAXONOMY = "not in the taxonomy"
GENUS_ONLY = "genus-only"
AMBIGUOUS = "ambiguous"

_HYBRID_MARKERS = ("×", "x")


def _plain_words(name: str) -> list[str]:
    """The words of a name without its hybrid markers."""
    return [word.lstrip("×") for word in name.split() if word not in _HYBRID_MARKERS]


def _words(name: str) -> tuple[str, str]:
    """The genus and species words of a name, as written and without hybrid markers.

    What follows the species word (an infraspecific rank and name, an authorship, a cultivar)
    is cut. A name without a species word gives two empty strings.
    """
    words = name.split()
    plain = _plain_words(name)
    # A species word starts in lower case: `sp.`, a cultivar in quotes and an author do not
    # name a species.
    if len(plain) < 2 or not plain[1][0].islower() or plain[1] in ("sp.", "spp.", "sp"):
        return "", ""
    end = words.index(next(w for w in words[1:] if w.lstrip("×") == plain[1])) + 1
    return " ".join(words[:end]), " ".join(plain[:2])


def match(names: pl.Series, species: pl.DataFrame) -> pl.DataFrame:
    """One row per name, in their order: `name`, `species` and `reason`.

    `species` is the name of a species of the table, or null for a dropped name, which
    `reason` then explains. The rules apply in order, and the first that finds any species
    decides:

    1. the genus and species words of the name are a species,
    2. they are one when hybrid markers are left out on both sides,
    3. the whole name is an organism name that the table maps to a species, or else its
       genus and species words are those of such an organism name. An organism name with an
       infraspecific part (`var.`, `subsp.`, a third epithet) counts as a whole only: what
       LOTUS says of one variety does not say which species the bare name is.

    A rule that finds more than one species drops the name as ambiguous.
    """
    known = set(species["species"])
    hybrids: dict[str, set[str]] = {}
    for name in known:
        hybrids.setdefault(" ".join(_plain_words(name)), set()).add(name)
    # The species of each organism name, by the whole name and by its two words.
    whole: dict[str, set[str]] = {}
    bare: dict[str, set[str]] = {}
    for mapped, organism in (
        species.select("species", "names").explode("names").drop_nulls().iter_rows()
    ):
        words = _plain_words(organism)
        whole.setdefault(" ".join(words), set()).add(mapped)
        # What follows the species word starts in lower case when it is infraspecific.
        if not (len(words) > 2 and words[2][0].islower()):
            bare.setdefault(_words(organism)[1], set()).add(mapped)

    def resolve(name: str | None) -> tuple[str | None, str | None]:
        written, plain = _words(name or "")
        if not plain:
            return None, GENUS_ONLY
        found = (
            {written} & known
            or hybrids.get(plain)
            or whole.get(" ".join(_plain_words(name)))
            or bare.get(plain)
            or set()
        )
        if len(found) == 1:
            return next(iter(found)), None
        return None, AMBIGUOUS if found else NOT_IN_TAXONOMY

    resolved = {name: resolve(name) for name in set(names)}
    return pl.DataFrame(
        [(name, *resolved[name]) for name in names],
        schema={"name": pl.String, "species": pl.String, "reason": pl.String},
        orient="row",
    )
