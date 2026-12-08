"""Independent linear-end and circular-donor origin checks; no Qt application."""
import copy
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from cloning.golden_gate_mixed import MixedComponent, plan_mixed, link_history
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer, reverse_complement
from core.sequence_orientation import orient_sequence
from core.experiment_history import validate_history
from tests.test_golden_gate_direct_vector import fixture
from tests.test_gibson_simulation import dna


def source(payload, left, right, enzyme):
    info = GOLDEN_GATE_ENZYMES[enzyme]
    head = 'GCGC' + info['pattern'] + 'A' * info['cut_offset']
    tail = 'T' * info['cut_offset'] + reverse_complement(info['pattern']) + 'GCGC'
    start = len(head) + len(left)
    result = Sequence(name='Generated boundary donor', seq=head+left+payload+right+tail,
                      topology='linear', features=[Feature(name='Payload marker',
                      start=start, end=start+len(payload))])
    result.primers = [Primer(name='Generated retained oligo', sequence=payload[10:30],
                            start=start+10, end=start+30)]
    return result


def expected_rejection(message):
    return any(term in message for term in ('internal ', 'additional or invalid',
                                           'needs exactly 2'))


linear = []
rejected = []
circular = []
for enzyme, info in GOLDEN_GATE_ENZYMES.items():
    width = info['overhang']
    a, b, c = ('GCTT', 'CGAG', 'AATG') if width == 4 else ('GCT', 'CGA', 'AAT')
    for modes in (('digest', 'pcr'), ('pcr', 'digest'), ('digest', 'digest')):
        one, two = dna(71, 90), dna(72, 90)
        sources = [source(one, a, b, enzyme) if modes[0] == 'digest' else
                   Sequence(name='PCR first', seq=a+one, topology='linear'),
                   source(two, b, c, enzyme) if modes[1] == 'digest' else
                   Sequence(name='PCR last', seq=two+c, topology='linear')]
        before = [copy.deepcopy(s.to_dict()) for s in sources]
        try:
            plan = plan_mixed([MixedComponent(s, m) for s, m in zip(sources, modes)],
                              enzyme, circular=False)
        except ValueError as error:
            assert expected_rejection(str(error)), (enzyme, modes, str(error))
            rejected.append(dict(enzyme=enzyme, modes=modes, reason=str(error)))
            continue
        # Terminal PCR consensus windows remain exposed. The one shared internal
        # fusion is consumed once; neither selected template is silently trimmed.
        left = a+one+b if modes[0] == 'digest' else sources[0].seq[:width]+sources[0].seq+b
        right = b+two+c if modes[1] == 'digest' else b+sources[1].seq+sources[1].seq[-width:]
        assert plan.product.seq == left+right[width:]
        assert plan.product.topology == 'linear' and len(plan.overhangs) == 1
        assert [s.to_dict() for s in sources] == before
        for s in sources:
            for feature in s.features:
                assert any(plan.product.seq[f.start:f.end] == s.seq[feature.start:feature.end]
                           for f in plan.product.features if f.name == feature.name)
        link_history(plan, plan.product)
        validate_history(plan.product._saved_provenance)
        linear.append(dict(enzyme=enzyme, modes=modes, bases=len(plan.product)))

    vector, donor, backbone, _ = fixture(enzyme)
    direct = source(donor.seq, a, c, enzyme)
    direct.topology = 'circular'
    for origin in (0, 1, 11, len(direct)-2, direct.features[0].start+10):
        rotated = orient_sequence(direct, 'rotate_origin', origin)
        before = copy.deepcopy(rotated.to_dict())
        plan = plan_mixed([MixedComponent(vector, 'digest', True),
                           MixedComponent(rotated, 'digest')], enzyme)
        assert plan.product.seq == backbone+donor.seq
        markers = [f for f in plan.product.features if f.name == 'Payload marker']
        assert len(markers) == 1
        feature = markers[0]
        parts = feature.parts or [(feature.start, feature.end)]
        assert ''.join(plan.product.seq[x:y] for x, y in parts) == donor.seq
        oligos = [p for p in plan.product.primers if p.name == 'Generated retained oligo']
        assert len(oligos) == 1 and oligos[0].sequence == donor.seq[10:30]
        assert rotated.to_dict() == before and plan.primers == []
        circular.append(dict(enzyme=enzyme, source_origin=origin))

assert len(linear)+len(rejected) == 3*len(GOLDEN_GATE_ENZYMES)
assert len(circular) == 5*len(GOLDEN_GATE_ENZYMES)
report = dict(passed=True, linear_cases=len(linear), explicit_sequence_rejections=len(rejected),
              circular_donor_origin_cases=len(circular), enzyme_geometries=len(GOLDEN_GATE_ENZYMES),
              linear=linear, rejections=rejected, circular=circular,
              model_sha256=hashlib.sha256((ROOT/'cloning/golden_gate_mixed.py').read_bytes()).hexdigest(),
              scope='Independent literal linear terminal windows and circular-donor origins, '
                    'including annotations, retained ordered oligos, unchanged sources and history.')
(ROOT/'validation/preview-68-edge-matrix.json').write_text(json.dumps(report, indent=2))
print({k: v for k, v in report.items() if k not in ('linear', 'rejections', 'circular')})
