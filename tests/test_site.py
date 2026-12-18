from exon_constraint.site import clinvar_category, junctions_c, nmd_escape_from, skip_effect

# CDS: ATG AAA GGG CCC TTT GAT TGA  -> M K G P F D *
CDS = 'ATGAAAGGGCCCTTTGATTGA'


def test_inframe_skip():
    # exon = c.4-9 (AAAGGG), exons: c.1-3 | 4-9 | 10-21
    e = skip_effect(CDS, 4, 9, junctions=[3, 9])
    assert e['frame'] == 'in-frame'
    assert e['hgvs_p'] == 'p.(Lys2_Gly3del)'
    assert e['aa_removed'] == 2 and e['nmd'] is False


def test_inframe_skip_split_codons_delins():
    # exon c.5-10 (AAGGGC): new CDS ATG A + CC TTT ... = ATG ACC TTT GAT TGA -> M T F D
    e = skip_effect(CDS, 5, 10, junctions=[4, 10])
    assert e['hgvs_p'] == 'p.(Lys2_Pro4delinsThr)'
    assert e['aa_removed'] == 3


def test_frameshift_skip_nmd():
    # long last exons so the new stop lands > 50 nt upstream of the last junction
    cds = 'ATG' + 'AAA' + 'G' + 'CTA' * 30 + 'GGG' * 30 + 'TAA'
    # exons: c.1-6 | c.7-7 (1 nt) | rest; junctions [6, 7] plus a 3'UTR junction far downstream
    e = skip_effect(cds, 7, 7, junctions=[6, 7, len(cds) + 200])
    assert e['frame'] == 'frameshift'
    assert e['hgvs_p'] == 'p.(Ala3Leufs*61)'   # ATG AAA [G]CT ACT -> ATG AAA CTA ...
    assert e['ptc_c'] is not None and e['nmd'] is True


def test_frameshift_skip_escape_last_junction():
    cds = 'ATG' + 'AAA' + 'G' + 'CTA' * 30 + 'GGG' * 30 + 'TAA'
    e = skip_effect(cds, 7, 7, junctions=[6, 7])   # after skipping, last junction is at c.6
    assert e['nmd'] is False


def test_junctions_and_escape():
    j = junctions_c([100, 50, 200], cds_offset=60)   # 5'UTR 60 nt
    assert j == [40, 90]
    assert nmd_escape_from(j) == 41


def test_clinvar_category():
    assert clinvar_category('NM_000546.6(TP53):c.375+1G>A') == 'splice'
    assert clinvar_category('NM_000546.6(TP53):c.376-15T>G') == 'splreg'
    assert clinvar_category('NM_000546.6(TP53):c.743G>A (p.Arg248Gln)') == 'mis'
    assert clinvar_category('NM_000546.6(TP53):c.637C>T (p.Arg213Ter)') == 'non'
    assert clinvar_category('NM_000546.6(TP53):c.215del (p.Pro72fs)') == 'fs'
    assert clinvar_category('NM_000546.6(TP53):c.639A>G (p.Arg213=)') == 'syn'
    assert clinvar_category('NM_000546.6(TP53):c.1A>G (p.Met1?)') == 'start'
    assert clinvar_category('NM_000546.6(TP53):c.700_702del (p.Tyr234del)') == 'inframe'
