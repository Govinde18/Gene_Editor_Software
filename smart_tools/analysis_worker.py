"""Isolated analysis entry point shared by source and frozen builds."""
import json
from dataclasses import asdict


def run(input_path, output_path):
    try:
        with open(input_path, encoding="utf-8") as stream:
            task = json.load(stream)
        kind, args = task["kind"], task["args"]
        if kind == "pairwise":
            from smart_tools.alignment import align_dna
            result = asdict(align_dna(**args))
        elif kind == "protein_pairwise":
            from smart_tools.protein_alignment import align_proteins
            result=align_proteins(**args)
        elif kind=="project_search":
            from core.project_search import search_project
            result=search_project(**args)
        elif kind == "msa":
            from smart_tools.msa import align_multiple
            result = asdict(align_multiple(**args))
        elif kind=='advanced_msa':
            from smart_tools.advanced_msa import align_engine
            result=align_engine(**args)
        elif kind=='ncbi_import':
            from core.ncbi_import import fetch_records
            result=fetch_records(**args)
        elif kind=='contigs':
            from smart_tools.contigs import assemble_reads
            result=assemble_reads(**args)
        elif kind=='reference_review':
            from smart_tools.plasmid_verify import verify_plasmid
            result=verify_plasmid(**args)
        elif kind=='crispr':
            from smart_tools.crispr import analyze_guides
            result=analyze_guides(**args)
        elif kind=='bulk_annotation':
            from core.bulk_annotation import detect_documents
            result=detect_documents(**args)
        elif kind=='gel_preview':
            from core.gel_simulation import simulate_gel
            result=simulate_gel(**args)
        elif kind=='pcr_preview':
            from core.pcr_plan import preview_pcr
            result=preview_pcr(**args)
        elif kind=='primer_library':
            from core.primer_database import preview_library_annotation
            from core.sequence import Sequence
            result=preview_library_annotation(Sequence.from_dict(args['sequence']),args['entries'],**args.get('options',{}))
        elif kind == "coverage":
            from smart_tools.coverage import review_reads
            result = review_reads(**args)
        elif kind=='indexed_project_search':
            from core.project_index import search_index
            result=search_index(**args)
        elif kind=='rna_fold':
            from core.rna import fold_rna
            result=fold_rna(**args)
        elif kind == "molecular_tools":
            from core.sequence import Sequence
            from cloning.pcr_workflows import overlap_extension,primer_pcr,mutation_proposal,silent_site_candidates
            action=args["action"];kw=args.get("parameters",{})
            if action=="primer_analysis":
                from primer_design.advanced_analysis import analyze_oligos
                result={"report":analyze_oligos(**kw)}
            elif action=="silent":
                sequence=Sequence.from_dict(args["sequence"])
                index=kw.pop("feature_index")
                result={"candidates":silent_site_candidates(sequence,sequence.features[index],**kw)}
            else:
                if action=="overlap":product,report=overlap_extension(**kw)
                elif action=="primer_pcr":product,report=primer_pcr(Sequence.from_dict(args["sequence"]),**kw)
                elif action=="mutation":product,report=mutation_proposal(Sequence.from_dict(args["sequence"]),**kw)
                else:raise ValueError("Unknown molecular tool")
                result={"sequence":product.to_dict(),"report":report}
        elif kind == "features":
            from core.feature_library import FeatureLibrary
            from core.sequence import Sequence
            result={"features":[feature.to_dict() for feature in FeatureLibrary(args["templates"]).detect(Sequence.from_dict(args["sequence"]),
                similarity=args.get("similarity",False),min_identity=args.get("min_identity",.95),min_coverage=args.get("min_coverage",.8),protein=args.get("protein",False))]}
        else:
            raise ValueError("Unknown analysis")
        response = {"result": result}
    except Exception as exc:
        response = {"error": str(exc)}
    with open(output_path, "w", encoding="utf-8") as stream:
        json.dump(response, stream)
