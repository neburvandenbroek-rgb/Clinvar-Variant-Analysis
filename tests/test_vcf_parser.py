import pytest
from src.utils.vcf_parser import make_variant_key, parse_info_field, parse_vcf_record


def test_variant_key_strips_chr():
    assert make_variant_key("chr1", "100", "A", "G") == "1:100:A:G"


def test_variant_key_strips_chr_uppercase():
    assert make_variant_key("Chr1", "100", "A", "G") == "1:100:A:G"


def test_variant_key_no_leading_zeros():
    assert make_variant_key("1", "00100", "A", "G") == "1:100:A:G"


def test_variant_key_uppercase_alleles():
    assert make_variant_key("2", "500", "a", "g") == "2:500:A:G"


def test_variant_key_x_chromosome():
    assert make_variant_key("chrX", "1000", "C", "T") == "X:1000:C:T"


def test_parse_info_clnrevstat_with_commas():
    info = "CLNREVSTAT=criteria_provided,_single_submitter;CLNSIG=Benign"
    d = parse_info_field(info)
    assert d["CLNREVSTAT"] == "criteria_provided,_single_submitter"
    assert d["CLNSIG"] == "Benign"


def test_parse_info_flag_only_key():
    d = parse_info_field("DBSNP;CLNSIG=VUS")
    assert d["DBSNP"] is True
    assert d["CLNSIG"] == "VUS"


def _make_vcf_line(chrom="1", pos="100", ref="A", alt="G",
                   clnsig="Benign", clnvc="single_nucleotide_variant",
                   origin="1", extra=""):
    info = (f"CLNSIG={clnsig};CLNVC={clnvc};ORIGIN={origin}"
            f";CLNREVSTAT=criteria_provided,_single_submitter"
            f";MC=SO:0001583|missense_variant;GENEINFO=GENE1:1234")
    if extra:
        info += f";{extra}"
    return f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t{info}\n"


def test_parse_vcf_record_basic():
    line = _make_vcf_line()
    rec = parse_vcf_record(line)
    assert rec is not None
    assert rec["variant_key"] == "1:100:A:G"
    assert rec["clnsig_raw"] == "Benign"
    assert rec["clnvc"] == "single_nucleotide_variant"
    assert rec["mc_raw"] == "SO:0001583|missense_variant"


def test_skip_header_line():
    assert parse_vcf_record("##fileformat=VCFv4.1\n") is None
    assert parse_vcf_record("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n") is None


def test_skip_multiallelic():
    line = _make_vcf_line(alt="G,T")
    assert parse_vcf_record(line) is None


def test_skip_no_clnsig():
    info = "CLNVC=single_nucleotide_variant;ORIGIN=1"
    line = f"1\t100\t.\tA\tG\t.\t.\t{info}\n"
    assert parse_vcf_record(line) is None


def test_skip_somatic_origin():
    line = _make_vcf_line(origin="2")
    assert parse_vcf_record(line) is None


def test_germline_somatic_origin_kept():
    """ORIGIN=3 (germline+somatic) should be kept."""
    line = _make_vcf_line(origin="3")
    assert parse_vcf_record(line) is not None


def test_variant_key_normalised_in_record():
    line = _make_vcf_line(chrom="chr1", pos="0100", ref="a", alt="g")
    rec = parse_vcf_record(line)
    assert rec["variant_key"] == "1:100:A:G"
