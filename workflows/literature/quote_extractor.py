"""Deterministic, verbatim-quote-anchored extraction of lectin and bioactivity facts from article text.

Every extracted value carries the exact sentence it came from, its character offsets inside a named
source section, a locator and a SHA-256 of the quote. ``verify_evidence`` re-checks that each quote is a
verbatim slice of the section text, so an extraction can never cite text that is not in the source.
The extractor uses regular expressions only. It does not call a language model.
"""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass
from typing import Any
import xml.etree.ElementTree as ET

NUM = r"\d{1,3}(?:,\d{3})+(?:\.\d+)?|\d+(?:\.\d+)?"
PM = r"(?:\s*(?:±|\+/-)\s*\d+(?:\.\d+)?)?"
LIST_SEP = r"(?:\s*,\s*and\s+|\s*,\s*|\s+and\s+|\s+to\s+|\s*[-–]\s*)"

GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "μ": "µ"}
CELL_CONTEXT = re.compile(r"(?i)\b(cell|cells|cell line|carcinoma|proliferat\w*|cytotox\w*|growth|viability|EAC|MTT)\b")
INHIBITION_CONTEXT = re.compile(r"(?i)(inhibit\w*|reduc\w*|decreas\w*|suppress\w*|viability)")
NON_CANCER_CONTEXT = re.compile(
    r"(?i)(biofilm|bacteri\w*|fung\w*|\bcoli\b|Staphylococcus|Shigella|Artemia|nauplii|survival|burden|weight|"
    r"hemoglobin|haemoglobin|\bRBC\b|\bWBC\b|neutral sugar|hemagglutinat\w*\s+activity)"
)
AGGLUTINATION = re.compile(r"(?i)(h(a)?emagglutinat\w*|agglutinat\w*)")
INHIBIT_VERB = re.compile(r"(?i)\b(inhibit\w*|reduced|abolish\w*|block\w*|prevent\w*)\b")

SUGAR_PATTERNS = [
    r"(?:\d-\s?[Nn]itrophenyl|[Mm]ethyl)\s*-\s*[αβ]\s*-\s*[dD]\s*-\s*\w*pyranoside",
    r"N-acetyl-[dD]-(?:galactosamine|glucosamine)",
    r"(?:asialo-?\s?)?(?:fetuin|mucins?|thyroglobulin|ovalbumin|mannan|inulin|chitin|chitotriose|chitobiose)",
    r"[dDlL]-(?:galactose|glucose|mannose|lactose|rhamnose|fucose|arabinose|xylose|maltose|sucrose|cellobiose|raffinose|melibiose|"
    r"galactosamine|glucosamine|GalNAc|GlcNAc)",
    r"(?:galactose|glucose|mannose|lactose|rhamnose|fucose|arabinose|xylose|maltose|sucrose|cellobiose|raffinose|melibiose|"
    r"galactosamine|glucosamine|GalNAc|GlcNAc)",
]
SUGAR_RE = re.compile("|".join(f"(?:{p})" for p in SUGAR_PATTERNS), re.IGNORECASE)

CELL_NAMES = [
    r"Ehrlich ascites carcinoma", r"EAC", r"HeLa", r"Jurkat", r"K562", r"Hep\s?G2", r"Neuro\s?2a", r"Caco-2",
    r"Vero", r"MCF-?7", r"A-?549", r"U87", r"HT-?29", r"HL-?60", r"SKBR3", r"T47D", r"HNO-97",
]
CELL_CODE = r"[A-Z]{1,3}-?\d{2,4}[A-Za-z]?\d?"
NON_CELL_CODES = {"IC50", "LC50", "LD50", "EC50", "ED50", "RPMI1640", "RPMI-1640", "SDS"}
CELL_RE = re.compile(r"(?<![\w-])(?:" + "|".join(CELL_NAMES) + "|" + CELL_CODE + r")(?![\w-])")

POTENCY_KEY = re.compile(r"(?P<key>LC50|LD50|IC50|IC\(50\)|EC50|ED50)")
UNIT = r"(?P<unit>[µμu]g\s*/\s*m[lL]|mg\s*/\s*m[lL]|ng\s*/\s*m[lL]|[µμ]M|nM|mM|microg|[µμ]g)"
FILLER = r"(?:\s+(?:values?|was|were|is|are|of|calculated|to|be|about|approximately|=|:))*"


@dataclass(frozen=True)
class Section:
    """A named piece of source text. Offsets in evidence refer to ``text``."""

    locator: str
    text: str


def plain_text(raw: str) -> str:
    """Strip markup and entity artefacts so quotes can be checked against a stable plain string."""
    text = re.sub(r"<[^>]+>", "", raw or "")
    return text.replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&")


def normalize_term(term: str) -> str:
    """Lowercase, convert Greek letters and drop punctuation so spelling variants compare equal."""
    for char, name in GREEK.items():
        term = term.replace(char, name)
    term = term.lower()
    if term in {"ehrlich ascites carcinoma"}:
        return "eac"
    return re.sub(r"[^a-z0-9µ]", "", term)


def normalize_unit(unit: str) -> str:
    unit = re.sub(r"\s+", "", unit).replace("μ", "µ").replace("microg", "µg").replace("ug", "µg")
    return unit.replace("mL", "ml")


def to_float(token: str) -> float:
    return float(token.replace(",", ""))


def split_sentences(text: str) -> list[tuple[int, int]]:
    """Return (start, end) offsets of sentences in ``text`` without altering it."""
    spans, start = [], 0
    for match in re.finditer(r"(?<=[.!?])\s+(?=[A-Z(\[])", text):
        end = match.start()
        before = text[max(0, end - 6):end]
        if re.search(r"(?:\b[A-Za-z]|Linn|sp|Lam|al|vs|cf)\.$", before):
            continue
        if text[start:end].strip():
            spans.append((start, end))
        start = match.end()
    if text[start:].strip():
        spans.append((start, len(text)))
    return spans


def _evidence(field: str, value: Any, unit: str | None, section: Section, span: tuple[int, int]) -> dict[str, Any]:
    quote = section.text[span[0]:span[1]]
    return {
        "field": field,
        "value": value,
        "unit": unit,
        "quote": quote,
        "locator": section.locator,
        "char_start": span[0],
        "char_end": span[1],
        "quote_sha256": hashlib.sha256(quote.encode("utf-8")).hexdigest(),
    }


def _numbers_before(sentence: str, end: int) -> list[float]:
    """Numbers in the list that ends at end (for patterns such as '160, 60, 52 and 38 kDa')."""
    prefix = sentence[:end]
    match = re.search(rf"((?:(?:{NUM}){PM}{LIST_SEP})*(?:{NUM}))\s*{PM}\s*-?\s*$", prefix)
    if not match:
        return []
    return [to_float(token) for token in re.findall(NUM, re.sub(PM, "", match.group(1)))]


def extract_mass(sentence: str) -> list[tuple[float, str]]:
    found = []
    for match in re.finditer(r"(?P<unit>kDa|KDa|kD|Da)\b", sentence):
        values = _numbers_before(sentence, match.start())
        for value in values:
            kda = value / 1000.0 if match.group("unit") == "Da" else value
            if match.group("unit") == "Da" and value < 1000:
                continue
            found.append((round(kda, 4), "kDa"))
    return found


def extract_sugars(sentence: str, window: str) -> list[str]:
    """Sugars named in sentence when the sentence or its predecessor reports agglutination inhibition."""
    if not (AGGLUTINATION.search(window) and INHIBIT_VERB.search(window)):
        return []
    return [match.group(0) for match in SUGAR_RE.finditer(sentence)]


def extract_cell_lines(sentence: str) -> list[str]:
    if not CELL_CONTEXT.search(sentence):
        return []
    return [m.group(0) for m in CELL_RE.finditer(sentence) if m.group(0).replace("-", "") not in NON_CELL_CODES]


def extract_percentages(sentence: str) -> list[float]:
    if not (CELL_CONTEXT.search(sentence) and INHIBITION_CONTEXT.search(sentence)) or NON_CANCER_CONTEXT.search(sentence):
        return []
    item = rf"(?:{NUM}){PM}\s*%?"
    pattern = re.compile(rf"((?:{item}{LIST_SEP})*(?:{NUM}){PM})\s*%")
    values: list[float] = []
    for match in pattern.finditer(sentence):
        values.extend(to_float(token) for token in re.findall(NUM, re.sub(PM, "", match.group(1))))
    return values


def extract_potency(sentence: str) -> list[tuple[float, str]]:
    """LC50, LD50, IC50, EC50 and ED50 values with units, including lists that share one trailing unit."""
    found: list[tuple[float, str]] = []
    pattern = re.compile(rf"(?P<num>{NUM}){PM}\s*(?:{UNIT})?")
    separator = re.compile(r"\s*(?:,\s*and\s+|,\s*|and\s+)?")
    for key in POTENCY_KEY.finditer(sentence):
        tail = sentence[key.end():key.end() + 140]
        lead = re.match(FILLER, tail)
        tail = (tail[lead.end():] if lead else tail).lstrip()
        position, pending = 0, []
        while (match := pattern.match(tail, position)):
            value = to_float(match.group("num"))
            if match.group("unit"):
                found.extend((item, normalize_unit(match.group("unit"))) for item in pending + [value])
                pending = []
            else:
                pending.append(value)
            gap = separator.match(tail, match.end())
            if gap.end() == match.end():
                break
            position = gap.end()
    return found


def is_in_vivo(sentence: str) -> bool:
    return bool(re.search(r"(?i)\b(mice|mouse)\b", sentence)) and bool(
        re.search(r"(?i)(in vivo|mg\s*/\s*kg|\bi\.p\.|injected|administered)", sentence)
    )


MECHANISM = re.compile(
    r"(?i)(apopto\w*|caspase\w*|cell[- ]cycle|G0\s*/\s*G1|G2\s*/\s*M|Bax|Bak|Bcl-?\w*)"
)
SUGAR_DEPENDENT = re.compile(
    r"(?i)(carbohydrate|sugar|glycan)[- ]dependent|in the presence of (?:the )?(?:inhibitory |competing )?(?:sugar|carbohydrate)"
    r"|pre-?incubat\w* with (?:the )?(?:inhibitory )?(?:sugar|carbohydrate)"
)


def is_mechanism(sentence: str) -> bool:
    return bool(MECHANISM.search(sentence)) and bool(CELL_CONTEXT.search(sentence))


def is_sugar_blocking(sentence: str) -> bool:
    return bool(SUGAR_DEPENDENT.search(sentence)) and bool(CELL_CONTEXT.search(sentence))


def extract_sections(sections: list[Section], source_key: str) -> list[dict[str, Any]]:
    """Run all field extractors over ``sections`` and return evidence records."""
    records: list[dict[str, Any]] = []
    for section in sections:
        spans = split_sentences(section.text)
        for index, span in enumerate(spans):
            sentence = section.text[span[0]:span[1]]
            window_span = (spans[index - 1][0] if index else span[0], span[1])
            window = section.text[window_span[0]:window_span[1]]
            for value, unit in extract_mass(sentence):
                records.append(_evidence("mw_kda", value, unit, section, span))
            for sugar in extract_sugars(sentence, window):
                records.append(_evidence("inhibitory_sugar", sugar, None, section, span))
            for cell in extract_cell_lines(sentence):
                records.append(_evidence("cell_line", cell, None, section, span))
            for pct in extract_percentages(sentence):
                records.append(_evidence("growth_inhibition_pct", pct, "%", section, span))
            for value, unit in extract_potency(sentence):
                records.append(_evidence("potency", value, unit, section, span))
            for field, test in (("in_vivo", is_in_vivo), ("mechanism", is_mechanism), ("sugar_blocking", is_sugar_blocking)):
                if test(sentence):
                    records.append(_evidence(field, True, None, section, span))
    for record in records:
        record["source_key"] = source_key
    return records


def verify_evidence(records: list[dict[str, Any]], sections: list[Section]) -> list[str]:
    """Return errors for records whose quote is not a verbatim slice of its section."""
    by_locator = {section.locator: section.text for section in sections}
    errors = []
    for record in records:
        text = by_locator.get(record["locator"])
        if text is None:
            errors.append(f"unknown locator {record['locator']}")
        elif text[record["char_start"]:record["char_end"]] != record["quote"]:
            errors.append(f"quote mismatch in {record['locator']} for {record['field']}={record['value']}")
        elif hashlib.sha256(record["quote"].encode("utf-8")).hexdigest() != record["quote_sha256"]:
            errors.append(f"quote hash mismatch for {record['field']}={record['value']}")
    return errors


def abstract_sections(abstract: str) -> list[Section]:
    return [Section("abstract", plain_text(abstract))]


def jats_sections(xml_bytes: bytes) -> list[Section]:
    """Split a JATS article into abstract, body paragraphs and table or figure captions with path locators."""
    root = ET.fromstring(xml_bytes)
    sections: list[Section] = []

    def text_of(node: ET.Element) -> str:
        return re.sub(r"\s+", " ", "".join(node.itertext())).strip()

    abstract = root.find(".//abstract")
    if abstract is not None:
        sections.append(Section("abstract", text_of(abstract)))

    def walk(node: ET.Element, path: str) -> None:
        paragraph = 0
        for child in node:
            if child.tag == "sec":
                title = child.find("title")
                label = text_of(title) if title is not None else "untitled"
                walk(child, f"{path}/{label}")
            elif child.tag == "p":
                paragraph += 1
                sections.append(Section(f"{path}/p{paragraph}", text_of(child)))
            elif child.tag in {"table-wrap", "fig"}:
                label = child.find("label")
                caption = child.find("caption")
                name = text_of(label) if label is not None else child.tag
                if caption is not None:
                    sections.append(Section(f"{path}/{name}/caption", text_of(caption)))
                if child.tag == "table-wrap":
                    for row_number, row in enumerate(child.iter("tr"), start=1):
                        row_text = " | ".join(text_of(cell) for cell in row)
                        if row_text.strip(" |"):
                            sections.append(Section(f"{path}/{name}/row{row_number}", row_text))

    body = root.find(".//body")
    if body is not None:
        walk(body, "body")
    return sections
