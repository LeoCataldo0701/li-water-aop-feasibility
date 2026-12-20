# well_data.py
# Real BOMARC contamination data from Suffolk County investigations

BOMARC_WELLS = {
    "BOM-25": {
        "location": "BOMARC Site, Westhampton",
        "compounds": { 
            "PFOA" : {"level_ng_l": 100, "gac_removal": 0.75},
            "PFOS" : {"level_ng_l": 27, "gac_removal": 0.70},
            "PFBA" : {"level_ng_l": 150, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    },
    "BOM-26": {
        "location": "BOMARC Site, Westhampton",
        "compounds": { 
            "PFOA" : {"level_ng_l": 27, "gac_removal": 0.75},
            "PFOS" : {"level_ng_l": 120, "gac_removal": 0.70},
            "PFBA" : {"level_ng_l": 61, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    },
    "Pines MWG-2": {
        "location": "Drinking Water Wellhead",
        "compounds": { 
            "PFOA" : {"level_ng_l": 27, "gac_removal": 0.75},
            "PFOS" : {"level_ng_l": 120, "gac_removal": 0.70},
            "PFBA" : {"level_ng_l": 99, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    
  },
    "BOM-7": {
      "location": "BOMARC Site, Westhampton",
        "compounds": { 
            "PFOA" : {"level_ng_l": 13, "gac_removal": 0.75},
            "PFOS" : {"level_ng_l": 1.4, "gac_removal": 0.70},
            "PFBA" : {"level_ng_l": 5.6, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    },
    "BOM-11": {
       "location": "BOMARC Site, Westhampton",
        "compounds": { 
            "PFOA" : {"level_ng_l": 11, "gac_removal": 0.75},
            "PFOS" : {"level_ng_l": 2, "gac_removal": 0.70},
            "PFBA" : {"level_ng_l": 4.3, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    },
      "BOM-17": {
         "location": "BOMARC Site, Westhampton",
         "compounds": { 
             "PFOA" : {"level_ng_l": 99, "gac_removal": 0.75},
             "PFOS" : {"level_ng_l": .73, "gac_removal": 0.70},
             "PFBA" : {"level_ng_l": 2, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    },
      "BOM-19": {
         "location": "BOMARC Site, Westhampton",
         "compounds": { 
             "PFOA" : {"level_ng_l": 15, "gac_removal": 0.75},
             "PFOS" : {"level_ng_l": 39, "gac_removal": 0.70},
             "PFBA" : {"level_ng_l": 4.3, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    },
      "BOM-21": {
         "location": "BOMARC Site, Westhampton",
         "compounds": { 
             "PFOA" : {"level_ng_l": 21, "gac_removal": 0.75},
             "PFOS" : {"level_ng_l": 4.2, "gac_removal": 0.70},
             "PFBA" : {"level_ng_l": 5.5, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    },
      "BOM-22": {
         "location": "BOMARC Site, Westhampton",
         "compounds": { 
             "PFOA" : {"level_ng_l": 13, "gac_removal": 0.75},
             "PFOS" : {"level_ng_l": 13, "gac_removal": 0.70},
             "PFBA" : {"level_ng_l": 1.3, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    },
      "BOM-23": {
         "location": "BOMARC Site, Westhampton",
         "compounds": { 
             "PFOA" : {"level_ng_l": 10, "gac_removal": 0.75},
             "PFOS" : {"level_ng_l": 13, "gac_removal": 0.70},
             "PFBA" : {"level_ng_l": 19, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    },
      "BOM-24": {
       "location": "BOMARC Site, Westhampton",
       "compounds": { 
           "PFOA" : {"level_ng_l": 22, "gac_removal": 0.75},
           "PFOS" : {"level_ng_l": 36, "gac_removal": 0.70},
           "PFBA" : {"level_ng_l": 5, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    },
      "BOM-28": {
         "location": "BOMARC Site, Westhampton",
         "compounds": { 
             "PFOA" : {"level_ng_l": 10, "gac_removal": 0.75},
             "PFOS" : {"level_ng_l": 3.7, "gac_removal": 0.70},
             "PFBA" : {"level_ng_l": 3.9, "gac_removal": 0.22},
        },
        "safe_limit_ng_l": 10,
        "date": "2024 Investigation"
    },
}

# Fixed field conditions (real Suffolk County groundwater)
FIELD_CONDITIONS = {
    "pH": 5.83,
    "temp_C": 12.9,
    "location": "Suffolk County, Long Island",
    "source": "USGS Finkelstein et al. 2025"
}

TREATMENT_OPTIONS = {
    "carbon": {
        "name": "Granular Activated Carbon (GAC)",
        "removal_percent": 75,
        "contact_time_min": None,
        "cost_per_liter": None,
        "description": "Literature adsorption benchmark (EPA 2020; Long et al. 2023)",
        "pros": ["Established municipal technology", "Effective for long-chain PFAS (PFOA, PFOS, PFNA)"],
        "cons": ["Poor removal of short-chain PFAS (PFBA ~22%)", "Transfers rather than destroys PFAS; requires media replacement"],
        "why": "GAC adsorbs long-chain PFAS well via hydrophobic interactions but captures short-chain PFBA poorly.",
    },
    "photo_fenton": {
        "name": "Photo-Fenton (Unvalidated Screening Model)",
        "removal_percent": None,
        "contact_time_min": None,
        "cost_per_liter": None,
        "description": "Homogeneous UV/Fenton screening model (pH 2.5–3.5 only)",
        "pros": ["Destructive oxidation pathway", "Transparent parameter provenance"],
        "cons": ["Unvalidated; underpredicts UV PFOA removal ~15x vs. Tang et al. (2012)", "Requires acidification below field pH (5.83) and UV energy"],
        "why": "Use photofenton.simulate() outputs instead of hardcoded removal, time, or cost values.",
    },
}

def format_crisis_message(well_name):
    """Summarize the highest measured compound relative to the 10 ng/L benchmark."""
    well = BOMARC_WELLS[well_name]
    max_comp_name, max_comp_data = max(
        well["compounds"].items(), key=lambda x: x[1]["level_ng_l"]
    )
    level = max_comp_data["level_ng_l"]
    multiplier = level / well["safe_limit_ng_l"]
    label = "benchmark" if max_comp_name == "PFBA" else "NY MCL"
    return f"{max_comp_name} at {level} ng/L ({multiplier:.1f}x the {well['safe_limit_ng_l']} ng/L {label})"

    }
}

def get_well_data(well_name):
    """Fetch well data by name"""
    return BOMARC_WELLS.get(well_name, None)

def get_treatment_comparison():
    """Return both treatment options"""
    return TREATMENT_OPTIONS

