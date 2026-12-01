"""Unit tests for the verbatim-quote-anchored literature extractor."""

import pytest

from workflows.literature.quote_extractor import (
    Section,
    extract_cell_lines,
    extract_mass,
    extract_percentages,
    extract_potency,
    extract_sections,
    extract_sugars,
    is_in_vivo,
    jats_sections,
    normalize_term,
    split_sentences,
    verify_evidence,
)


def test_mass_handles_errors_lists_ranges_and_daltons():
    assert extract_mass("A lectin of 21±1kDa was found.") == [(21.0, "kDa")]
    assert extract_mass("bands of approximately 160, 60, 52, 40 and 38 kDa") == [
        (160.0, "kDa"), (60.0, "kDa"), (52.0, "kDa"), (40.0, "kDa"), (38.0, "kDa")]
    assert extract_mass("conjugates ranged from 26.9 to 63.9 kDa") == [(26.9, "kDa"), (63.9, "kDa")]
    assert extract_mass("confirmed as 19,333 Da") == [(19.333, "kDa")]
    assert extract_mass("a 33-kDa recombinant protein") == [(33.0, "kDa")]
    assert extract_mass("30 Da fragment") == []


def test_percentages_lists_errors_and_context():
    assert extract_percentages("36.44% and 66.66% growth inhibition of EAC cells") == [36.44, 66.66]
    assert extract_percentages("reducing cell viability by 38.78 ± 1.85%, 49.88 ± 1.11%, and 66.92 ± 3.60%") == [38.78, 49.88, 66.92]
    assert extract_percentages("inhibited 37.14% of biofilm formation of cells") == []
    assert extract_percentages("neutral sugar content of 6.32 %") == []


def test_potency_shares_units_and_ignores_filler():
    assert extract_potency("the LC50 value was calculated to be 84.0 µg/ml.") == [(84.0, "µg/ml")]
    assert extract_potency("IC50 values of 246 ± 0.17 and 376.4 ± 0.34 μg/ml, respectively") == [
        (246.0, "µg/ml"), (376.4, "µg/ml")]
    assert extract_potency("IC50 values of 70.66 μg/ml and 107.64 μg/ml") == [(70.66, "µg/ml"), (107.64, "µg/ml")]
    assert extract_potency("IC(50) of approximately 21.2 microg") == [(21.2, "µg")]
    assert extract_potency("no potency here") == []


def test_sugars_require_agglutination_inhibition_context():
    sentence = "The hemagglutination activity was inhibited by Methyl-β-d-galactopyranoside."
    assert extract_sugars(sentence, sentence) == ["Methyl-β-d-galactopyranoside"]
    assert extract_sugars("Lactose affinity chromatography was used.", "Lactose affinity chromatography was used.") == []
    window = "It agglutinated cells. Lactose was the most potent inhibitory sugar."
    assert extract_sugars("Lactose was the most potent inhibitory sugar.", window) == ["Lactose"]


def test_cell_lines_and_in_vivo():
    assert extract_cell_lines("Growth of SW480 and SW48 cells was inhibited.") == ["SW480", "SW48"]
    assert extract_cell_lines("RPMI-1640 medium was used for the cell assay with IC50 reporting") == []
    assert is_in_vivo("The lectin was injected (i.p.) into EAC mice for five days.")
    assert not is_in_vivo("The lectin agglutinated mice erythrocytes.")


def test_sentence_split_preserves_offsets_and_abbreviations():
    text = "Kaempferia rotunda Linn. is a plant. It gave 21.2 kDa. A. flavum was used."
    spans = split_sentences(text)
    assert "".join(text[a:b] for a, b in spans).replace(" ", "") == text.replace(" ", "")
    assert text[spans[0][0]:spans[0][1]].endswith("is a plant.")


def test_every_quote_is_verbatim_and_tampering_is_detected():
    section = Section("abstract", "The lectin was 30 ± 1 kDa. It inhibited 40% EAC cell growth.")
    records = extract_sections([section], "demo")
    assert records and verify_evidence(records, [section]) == []
    records[0]["quote"] = records[0]["quote"] + " changed"
    assert verify_evidence(records, [section])
    records[0]["locator"] = "missing"
    assert verify_evidence(records, [section]) == ["unknown locator missing"]


def test_normalize_term_unifies_spellings():
    assert normalize_term("Methyl-β-d-galactopyranoside") == normalize_term("methyl-beta-D-galactopyranoside")
    assert normalize_term("Ehrlich ascites carcinoma") == "eac"
    assert normalize_term("A-549") == normalize_term("A549")


def test_jats_sections_carry_path_locators():
    xml = (b"<article><front><article-meta><abstract><p>Abstract text.</p></abstract></article-meta></front>"
           b"<body><sec><title>Results</title><p>Para one.</p><table-wrap><label>Table 1</label>"
           b"<caption><p>Caption.</p></caption><table><tr><td>MW</td><td>30 kDa</td></tr></table></table-wrap></sec></body></article>")
    locators = {s.locator: s.text for s in jats_sections(xml)}
    assert locators["abstract"] == "Abstract text."
    assert locators["body/Results/p1"] == "Para one."
    assert locators["body/Results/Table 1/caption"] == "Caption."
    assert locators["body/Results/Table 1/row1"] == "MW | 30 kDa"
    with pytest.raises(Exception):
        jats_sections(b"<broken")
