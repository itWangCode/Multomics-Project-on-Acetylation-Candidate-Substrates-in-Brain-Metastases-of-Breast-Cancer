"""Scientific data-integrity regressions for the offline BCBM counts atlas."""
import gzip
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from acetylomics.atlas import (align_libraries,describe_atlas,map_counts_to_symbols,
    normalize_full_library,read_geo_libraries,read_count_workbook,strip_ensembl_version)


class AtlasIntegrity(unittest.TestCase):
    def test_full_library_denominator_retains_unmapped_counts(self):
        original=pd.DataFrame({"s1":[10,90],"s2":[20,180]},index=["ENSG00000000001.4","not_an_ensg"])
        mapping=pd.Series({"ENSG00000000001":"SPP1"})
        mapped,table=map_counts_to_symbols(original,mapping)
        cpm,logcpm,library=normalize_full_library(original,mapped)
        np.testing.assert_allclose(cpm.loc["SPP1"],[100000,100000])
        self.assertEqual(table.mapping_status.tolist(),["mapped","unsupported_id_format"])
        np.testing.assert_allclose(library,[100,200])

    def test_version_normalization_does_not_guess_aliases(self):
        self.assertEqual(strip_ensembl_version("ENSG00000018408.11"),"ENSG00000018408")
        for unsupported in ["TAZ","WWTR1","ENSG00000018408.old","ENST00000018408.1"]:
            self.assertIsNone(strip_ensembl_version(unsupported))

    def test_complete_count_validation_rejects_bad_values_and_version_duplicates(self):
        class Worksheet:
            title="Sheet1"
            max_column=3
            def __init__(self,rows):self.rows=rows; self.max_row=len(rows)
            def iter_rows(self,values_only=True):return iter(self.rows)
        class Book:
            sheetnames=["Sheet1"]
            def __init__(self,rows):self.worksheets=[Worksheet(rows)]
            def close(self):pass
        for invalid in [-1,.5,"=SUM(1,2)",True,None,float("nan")]:
            rows=[("gene","s1","s2"),("ENSG00000000001.1",1,2),("ENSG00000000002.1",3,invalid)]
            with patch("openpyxl.load_workbook",return_value=Book(rows)):
                with self.assertRaises(ValueError):read_count_workbook("unused.xlsx")
        rows=[("gene","s1","s2"),("ENSG00000000001.1",1,2),("ENSG00000000001.2",3,4)]
        with patch("openpyxl.load_workbook",return_value=Book(rows)):
            with self.assertRaisesRegex(ValueError,"same Ensembl stable ID"):
                read_count_workbook("unused.xlsx")

    def test_official_sample_ids_reordered_not_position_matched(self):
        counts=pd.DataFrame([[1,2]],index=["A"],columns=["L2","L1"])
        samples=pd.DataFrame({"geo_accession":["GSM1","GSM2"]},index=["L1","L2"])
        aligned=align_libraries(counts,samples)
        self.assertEqual(aligned.geo_accession.tolist(),["GSM2","GSM1"])
        with self.assertRaisesRegex(ValueError,"differ"):
            align_libraries(counts,samples.rename(index={"L2":"guess_L2"}))

    def test_taz_excluded_even_if_input_annotation_contains_taz(self):
        counts=pd.DataFrame({"s1":[2,5,10],"s2":[8,3,2],"s3":[5,8,4]},index=["A","SPP1","TAZ"])
        samples=pd.DataFrame({"sample_id":counts.columns},index=counts.columns)
        results,coverage,associations,_=describe_atlas(counts,counts,samples,["A","TAZ"])
        taz=coverage.set_index("prior_gene").loc["TAZ"]
        self.assertTrue(taz.excluded_by_identifier_policy)
        self.assertFalse(taz.used_for_module)
        self.assertEqual(coverage.used_for_module.sum(),1)
        self.assertEqual(len(associations),3)

    def test_geo_rejects_guessed_or_mixed_library_metadata(self):
        prefix='!Sample_geo_accession\t"GSM1"\t"GSM2"\n!Sample_title\t"one"\t"two"\n!Sample_source_name_ch1\t"BCBM"\t"BCBM"\n!Sample_organism_ch1\t"Homo sapiens"\t"Homo sapiens"\n'
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"metadata.txt.gz"
            with gzip.open(path,"wt") as f:
                f.write(prefix+'!Sample_description\t"Library name: L1"\t"Library name: L2"\n')
            samples,_=read_geo_libraries(path,expected_samples=2)
            self.assertEqual(samples.index.tolist(),["L1","L2"])
            with gzip.open(path,"wt") as f:
                f.write(prefix+'!Sample_description\t"L1"\t"L2"\n')
            with self.assertRaisesRegex(ValueError,"explicit official"):
                read_geo_libraries(path,expected_samples=2)


if __name__=="__main__":unittest.main()
