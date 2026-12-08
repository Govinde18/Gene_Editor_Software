"""Declared molecule-wide methylation and linear-end preparation.

Unknown stays unknown. These declarations are not inferred from DNA letters.
Position-specific/hemi-methylation and reaction kinetics are outside this model.
"""
from copy import deepcopy

STATES=("unknown","yes","no")


def default_chemistry():
    return dict(dam="unknown",dcm="unknown",cpg="unknown",left_phosphate="unknown",
                right_phosphate="unknown",left_type="unknown",right_type="unknown",
                left_overhang="",right_overhang="")


def validate_chemistry(value):
    if not isinstance(value,dict) or set(value)-set(default_chemistry()):
        raise ValueError("Invalid molecule chemistry fields")
    result=default_chemistry();result.update(deepcopy(value))
    for name in ("dam","dcm","cpg","left_phosphate","right_phosphate"):
        if result[name] not in STATES:raise ValueError(f"Invalid chemistry state: {name}")
    for side in ("left","right"):
        kind,tail=result[side+"_type"],result[side+"_overhang"]
        if kind not in ("unknown","blunt","5prime","3prime") or not isinstance(tail,str) or len(tail)>60 or set(tail)-set("ACGT"):
            raise ValueError("Invalid DNA end description")
        if kind=="blunt" and tail:raise ValueError("A blunt end cannot have an overhang")
        if kind in ("5prime","3prime") and not tail:raise ValueError("An overhang end requires its physical 5′→3′ tail sequence")
    return result


def pcr_chemistry():
    result=default_chemistry()
    result.update(dam="no",dcm="no",cpg="no",left_type="blunt",right_type="blunt",left_phosphate="no",right_phosphate="no")
    return result


def ligation_status(vector_phosphate,insert_phosphate):
    if vector_phosphate not in STATES or insert_phosphate not in STATES:raise ValueError("Phosphate state must be yes, no or unknown")
    if vector_phosphate==insert_phosphate=="no":
        raise ValueError("Neither fragment has 5′ phosphates: ordinary ligase cannot seal these junctions. Prepare phosphorylated ends first.")
    if "unknown" in (vector_phosphate,insert_phosphate):
        return "5′ phosphorylation is unknown; covalent ligation is conditional on end preparation."
    if "no" in (vector_phosphate,insert_phosphate):
        return "Only one fragment is phosphorylated: nicked junctions remain; host repair is not simulated."
    return "Both fragments have declared 5′ phosphates; end-sequence compatibility must also be checked."


def site_status(enzyme,chemistry):
    """Small, source-reviewed rules; all other methylation responses are unknown."""
    c=validate_chemistry(chemistry)
    if enzyme=="DpnI":
        return ("blocked","DpnI requires Dam-methylated GATC") if c["dam"]=="no" else (("allowed","Declared fully Dam methylated") if c["dam"]=="yes" else ("unknown","DpnI requires confirmed Dam methylation"))
    rule={"MboI":"dam","DpnII":"dam","HpaII":"cpg","SmaI":"cpg"}.get(enzyme)
    if rule:
        return ("blocked",f"Blocked by declared {rule} methylation") if c[rule]=="yes" else (("allowed",f"Declared unmethylated for {rule}") if c[rule]=="no" else ("unknown",f"{rule} methylation not specified"))
    if all(c[k]=="no" for k in ("dam","dcm","cpg")):
        return "allowed","No declared Dam/Dcm/CpG methylation; other modifications are not assessed"
    return "unknown","Methylation response not modeled for this enzyme; consult supplier data"


def enzyme_details(name):
    from restriction.enzyme_db import ENZYME_DB
    e=ENZYME_DB[name]
    suppliers=", ".join(e.get("suppliers",[])) or "Not listed in installed snapshot"
    return (f"{name}: {e['notation']}\nSuppliers: {suppliers}\nCatalogue source: {e.get('source','bundled recognition table')}\n"
            "Methylation rules: DpnI requires Dam; MboI/DpnII blocked by Dam; HpaII/SmaI blocked by CpG. Other responses are not inferred.\n"
            "Supplier availability is a bundled snapshot, not live inventory. Conditions and enzyme-specific exceptions require supplier review.\n"
            "Reference: https://www.neb.com/en/tools-and-resources/selection-charts/dam-dcm-and-cpg-methylation")
