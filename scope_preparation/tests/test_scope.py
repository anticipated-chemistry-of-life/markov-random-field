"""Each kind of inference scope, through `prepare`: which species the tree holds, and from
which roots."""

import json

import pytest


def _record(lineage: str, species: str) -> list[str]:
    """One LOTUS row. `lineage` lists the ranks above the species, from the domain to the
    genus, separated by `/`; an empty entry is a rank that LOTUS does not give."""
    return [
        "AAAAAAAAAAAAAA-ABCDEFGHIJ-N",
        "Terpenoids",
        "Steroids",
        "Sterols",
        species,
        *lineage.split("/"),
        species,
        "10.1/x",
        "C",
    ]


ROSALES = "Eukaryota/Plantae/Streptophyta/Magnoliopsida/Rosales"
ASTERALES = "Eukaryota/Plantae/Streptophyta/Magnoliopsida/Asterales"
SPONGES = "Eukaryota/Animalia/Porifera/Demospongiae/Chondrillida"
ANIMALS = "Eukaryota/Animalia/Arthropoda/Insecta/Phasmida"
BACTERIA = "Bacteria//Pseudomonadota/Gammaproteobacteria/Enterobacterales"
BACILLI = "Bacteria//Bacillota/Bacilli/Bacillales"
MARTYNIA = "Eukaryota/Plantae/Streptophyta/Magnoliopsida/Lamiales"

RECORDS = [
    _record(f"{ROSALES}/Rosaceae/Roseae/Rosa", "Rosa canina"),
    _record(f"{ROSALES}/Rosaceae/Roseae/Rosa", "Rosa gallica"),
    _record(f"{ROSALES}/Rosaceae/Rubeae/Rubus", "Rubus idaeus"),
    _record(f"{ROSALES}/Rosaceae//Prunus", "Prunus avium"),
    # No genus and no tribe.
    _record(f"{ROSALES}/Rhamnaceae//", "Ziziphus incertus"),
    # One genus name in two kingdoms.
    _record(f"{ASTERALES}/Asteraceae/Cichorieae/Chondrilla", "Chondrilla juncea"),
    _record(f"{ASTERALES}/Asteraceae/Cichorieae/Cichorium", "Cichorium intybus"),
    _record(f"{SPONGES}/Chondrillidae//Chondrilla", "Chondrilla nucula"),
    _record(f"{BACTERIA}/Enterobacteriaceae//Escherichia", "Escherichia coli"),
    # One genus name in two domains: a bacterium and a stick insect.
    _record(f"{BACILLI}/Bacillaceae//Bacillus", "Bacillus subtilis"),
    _record(f"{ANIMALS}/Bacillidae//Bacillus", "Bacillus rossius"),
    _record(
        "Archaea//Euryarchaeota/Halobacteria/Halobacteriales/Haloferacaceae//Haloferax",
        "Haloferax volcanii",
    ),
    # One species that LOTUS places in two lineages.
    _record(
        "Eukaryota/Fungi/Ascomycota/Saccharomycetes//Phaffomycetaceae//Cyberlindnera",
        "Cyberlindnera jadinii",
    ),
    _record(
        "Eukaryota/Fungi/Ascomycota/Saccharomycetes/Saccharomycetales/Saccharomycetaceae//"
        "Cyberlindnera",
        "Cyberlindnera jadinii",
    ),
    # One name for an order of mammals and a genus of plants.
    _record(
        "Eukaryota/Animalia/Chordata/Mammalia/Proboscidea/Elephantidae//Elephas",
        "Elephas maximus",
    ),
    _record(f"{MARTYNIA}/Martyniaceae//Proboscidea", "Proboscidea louisianica"),
    # One name at two ranks of one lineage, with another rank between them.
    _record(
        "Eukaryota/Chromista/Ochrophyta/Phaeophyceae/Fucales/Twice/Middle/Twice",
        "Twice solus",
    ),
    # A species name that another lineage uses for a genus.
    _record(f"{ROSALES}/Moraceae//Ficus", "Morus"),
    _record(f"{ROSALES}/Moraceae//Morus", "Morus alba"),
]


@pytest.fixture
def prepare(lotus_prepare):
    return lotus_prepare(RECORDS)


def _scope(prepare, name: str, *taxa: str):
    """Prepare the scope and return the edges of its species tree, child to parent."""
    options = [argument for taxon in taxa for argument in ("--taxon", taxon)]
    result = prepare(name, *(options or ["--all"]), "--lotus-only")
    assert result.exit_code == 0, result.output
    lines = (prepare.root / name / "species.tsv").read_text().splitlines()[1:]
    edges = dict(line.split("\t")[:2] for line in lines)
    assert len(edges) == len(lines), "a node has two parents"
    return edges


def _roots(edges: dict) -> set[str]:
    return set(edges.values()) - set(edges)


def _leaves(edges: dict) -> set[str]:
    return set(edges) - set(edges.values())


def test_a_single_species_is_rooted_at_its_genus(prepare):
    assert _scope(prepare, "s", "Rosa canina") == {"Rosa_canina": "Rosa"}


def test_a_species_without_a_genus_is_rooted_at_its_closest_ancestor(prepare):
    assert _scope(prepare, "s", "Ziziphus incertus") == {
        "Ziziphus_incertus": "Rhamnaceae"
    }


def test_several_taxa_are_rooted_at_their_closest_shared_ancestor(prepare):
    assert _scope(prepare, "s", "Rosa canina", "Rubus") == {
        "Rosa_canina": "Rosa",
        "Rosa": "Roseae",
        "Roseae": "Rosaceae",
        "Rubus_idaeus": "Rubus",
        "Rubus": "Rubeae",
        "Rubeae": "Rosaceae",
    }


def test_two_species_of_one_genus_are_rooted_at_it(prepare):
    assert _scope(prepare, "s", "Rosa canina", "Rosa gallica") == {
        "Rosa_canina": "Rosa",
        "Rosa_gallica": "Rosa",
    }


def test_a_taxon_inside_another_is_merged_into_it(prepare):
    family = _scope(prepare, "family", "Rosaceae")

    assert _roots(family) == {"Rosaceae"}
    assert _scope(prepare, "both", "Rosa canina", "Rosaceae", "Rosa") == family


def test_the_same_taxa_in_another_order_are_the_same_scope(prepare):
    _scope(prepare, "s", "Rubus", "Rosa canina")
    before = (prepare.root / "s" / "settings.json").read_bytes()

    again = prepare(
        "s",
        "--taxon",
        "Rosa canina",
        "--taxon",
        "Rubus",
        "--taxon",
        "Rubus",
        "--lotus-only",
    )

    assert again.exit_code == 0, again.output
    assert (prepare.root / "s" / "settings.json").read_bytes() == before


def test_taxa_of_two_domains_have_one_root_each(prepare):
    edges = _scope(prepare, "s", "Rosa canina", "Rosa gallica", "Escherichia coli")

    assert _roots(edges) == {"Rosa", "Escherichia"}
    assert _leaves(edges) == {"Rosa_canina", "Rosa_gallica", "Escherichia_coli"}


def test_all_of_lotus_has_one_root_per_domain_and_one_leaf_per_species(prepare):
    edges = _scope(prepare, "all")

    assert _roots(edges) == {"Archaea", "Bacteria", "Eukaryota"}
    assert _leaves(edges) == {
        row[-3].replace(" ", "_") for row in RECORDS
    }
    settings = json.loads((prepare.root / "all" / "settings.json").read_text())
    assert settings["scope"] == {"all": True}
    assert settings["counts"]["species_leaves"] == len(_leaves(edges))


def test_the_name_alone_resumes_the_full_scope(prepare):
    _scope(prepare, "all")
    (prepare.root / "all" / "settings.json").unlink()

    result = prepare("all")

    assert result.exit_code == 0, result.output
    assert (prepare.root / "all" / "settings.json").exists()


def test_all_and_taxon_together_are_refused(prepare):
    result = prepare("s", "--all", "--taxon", "Rosa", "--lotus-only")

    assert result.exit_code != 0
    assert "--all" in result.output and "--taxon" in result.output
    assert not (prepare.root / "s").exists()


def test_a_name_at_two_ranks_is_refused_with_both_ranks(prepare):
    result = prepare("s", "--taxon", "Proboscidea", "--lotus-only")

    assert result.exit_code != 0
    assert "order, genus" in result.output
    assert "genus:Proboscidea" in result.output or "order:Proboscidea" in result.output
    assert not (prepare.root / "s").exists()


def test_a_rank_qualified_name_takes_that_rank_only(prepare):
    assert _leaves(_scope(prepare, "plant", "genus:Proboscidea")) == {
        "Proboscidea_louisianica"
    }
    assert _leaves(_scope(prepare, "mammal", "order:Proboscidea")) == {
        "Elephas_maximus"
    }


def test_a_rank_that_does_not_hold_the_name_is_unknown(prepare):
    result = prepare("s", "--taxon", "family:Rosa", "--lotus-only")

    assert result.exit_code != 0
    assert "unknown taxon 'family:Rosa'" in result.output


def test_a_name_twice_in_one_lineage_leaves_a_tree(prepare):
    refused = prepare("s", "--taxon", "Twice", "--lotus-only")
    assert "family, genus" in refused.output

    for name, taxon in (("f", "family:Twice"), ("g", "genus:Twice")):
        edges = _scope(prepare, name, taxon)
        assert _roots(edges) == {"Twice"}
        assert _leaves(edges) == {"Twice_solus"}


def test_a_species_name_used_for_a_genus_elsewhere_stays_a_leaf(prepare):
    refused = prepare("s", "--taxon", "Morus", "--lotus-only")
    assert "genus, species" in refused.output

    edges = _scope(prepare, "family", "Moraceae")

    assert _roots(edges) == {"Moraceae"}
    assert _leaves(edges) == {"Morus", "Morus_alba"}


def test_a_species_in_two_lineages_is_one_leaf(prepare):
    edges = _scope(prepare, "s", "Cyberlindnera jadinii")
    assert edges == {"Cyberlindnera_jadinii": "Cyberlindnera"}

    edges = _scope(prepare, "c", "class:Saccharomycetes")
    assert _roots(edges) == {"Saccharomycetes"}
    assert _leaves(edges) == {"Cyberlindnera_jadinii"}


def test_a_genus_name_shared_between_kingdoms_leaves_no_childless_taxon(prepare):
    edges = _scope(
        prepare,
        "s",
        "Asteraceae",
        "Chondrillidae",
        "Escherichia coli",
    )

    assert _roots(edges) == {"Eukaryota", "Escherichia"}
    assert _leaves(edges) == {
        "Chondrilla_juncea",
        "Chondrilla_nucula",
        "Cichorium_intybus",
        "Escherichia_coli",
    }


def test_a_genus_taxon_in_two_kingdoms_is_one_root(prepare):
    edges = _scope(prepare, "s", "genus:Chondrilla")

    assert edges == {
        "Chondrilla_juncea": "Chondrilla",
        "Chondrilla_nucula": "Chondrilla",
    }


def test_a_name_shared_between_domains_keeps_each_species_in_its_own(prepare):
    edges = _scope(prepare, "s", "Bacillaceae", "Bacillidae")

    assert _roots(edges) == {"Bacillaceae", "Bacillidae"}
    assert _leaves(edges) == {"Bacillus_subtilis", "Bacillus_rossius"}
