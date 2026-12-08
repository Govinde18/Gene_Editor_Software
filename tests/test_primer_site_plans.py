"""Full-oligo annotation previews, omission reasons and bounded primer searches."""
import unittest,sqlite3,random
from pathlib import Path
from tempfile import TemporaryDirectory
from core.sequence import Sequence,COMPLEMENT
from core.primers import Primer
from core.primer_database import PrimerDatabase,preview_library_annotation


def dna():
    rng=random.Random(514);return ''.join(rng.choice('ACGT') for _ in range(180))


class PrimerSitePlans(unittest.TestCase):
    def test_both_strands_and_circular_origin_are_reported(self):
        text=dna();document=Sequence(seq=text,topology='circular');entries=[dict(name='forward',sequence=text[20:40]),dict(name='reverse',sequence=text[60:80].translate(COMPLEMENT)[::-1]),dict(name='origin',sequence=text[-7:]+text[:7])]
        result=preview_library_annotation(document,entries);hits={s['primer']['name']:s for s in result['sites']}
        self.assertEqual(len(hits),3);self.assertEqual(hits['reverse']['primer']['strand'],-1)
        self.assertEqual((hits['origin']['primer']['start'],hits['origin']['primer']['end']),(173,187))
        self.assertTrue(all(s['tm'] is not None for s in hits.values()));self.assertEqual(document.primers,[])
    def test_missing_ambiguous_long_and_duplicate_sites_are_explicit(self):
        text=dna();p=Primer(name='present',sequence=text[20:40],start=20,end=40,strand=1)
        document=Sequence(seq=text,topology='linear',primers=[p]);entries=[dict(name=p.name,sequence=p.sequence),dict(name='ambiguous',sequence='ACGTNACGT'),dict(name='too long',sequence='A'*200),dict(name='missing',sequence='A'*20)]
        result=preview_library_annotation(document,entries)
        self.assertEqual(result['sites'],[]);self.assertEqual(result['duplicates'],1);self.assertEqual(len(result['omitted']),3)
        self.assertIn('Ambiguous',result['omitted'][0]['reason']);self.assertIn('longer',result['omitted'][1]['reason']);self.assertIn('5′ tails',result['omitted'][2]['reason'])
    def test_label_filter_is_applied_before_the_result_limit(self):
        with TemporaryDirectory() as folder:
            database=PrimerDatabase(Path(folder)/'primers.sqlite')
            try:
                database.save_many([dict(name=f'a{i:03}',sequence='ACGTCAGT',labels=['other']) for i in range(20)]+[dict(name='z_target',sequence='ACGTCAGT',labels=['wanted'])])
                self.assertEqual([e['name'] for e in database.search(label='wanted',limit=1)],['z_target'])
            finally:database.close()
    def test_upsert_at_capacity_and_failed_batch_are_atomic(self):
        with TemporaryDirectory() as folder:
            database=PrimerDatabase(Path(folder)/'primers.sqlite')
            try:
                # Populate efficiently with valid, synthetic metadata.
                database.db.executemany('INSERT INTO primers VALUES (?,?,?,?,?,?,?)',[(str(i),str(i),'ACGTCAGT','[]','','',0) for i in range(50000)]);database.db.commit()
                database.save_many([dict(name='0',sequence='ACGTCAGT',stock='box B')]);self.assertEqual(database.search('0',limit=1)[0]['stock'],'box B')
                with self.assertRaisesRegex(ValueError,'50,000'):database.save_many([dict(name='0',sequence='ACGTCAGT',stock='should roll back'),dict(name='new',sequence='ACGTCAGT')])
                self.assertEqual(database.search('0',limit=1)[0]['stock'],'box B')
                self.assertEqual(database.db.execute('SELECT COUNT(*) FROM primers').fetchone()[0],50000)
            finally:database.close()


if __name__=='__main__':unittest.main()
