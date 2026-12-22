"""Load the Model comparison exact-section cache without triggering model processing."""

from farox25_analysis.enatl_sections import load_cache

enatl_exact_sections = load_cache()
enatl_exact_sections_by_id = {
    section["section_id"]: section for section in enatl_exact_sections["sections"]
}

