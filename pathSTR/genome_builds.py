"""Recognise the reference genome a VCF was made against, from the contig lengths in its header.

STRdust (like most callers) copies the reference's contig lengths into ##contig header lines.
The lengths of the main chromosomes differ between assemblies, so they identify the build;
the flavours of one assembly (UCSC hg19, GRCh37, b37, hs37d5; the GRCh38 analysis sets)
share them. Source: UCSC chrom.sizes for hg19, hg38 and hs1 (T2T-CHM13 v2.0).
"""
import re

BUILD_NAMES = {"hg19": "hg19/GRCh37", "hg38": "hg38/GRCh38", "t2t": "T2T-CHM13"}

# main chromosomes only, keyed without the "chr" prefix
CONTIG_LENGTHS = {
    "hg19": {
        "1": 249250621,
        "2": 243199373,
        "3": 198022430,
        "4": 191154276,
        "5": 180915260,
        "6": 171115067,
        "7": 159138663,
        "8": 146364022,
        "9": 141213431,
        "10": 135534747,
        "11": 135006516,
        "12": 133851895,
        "13": 115169878,
        "14": 107349540,
        "15": 102531392,
        "16": 90354753,
        "17": 81195210,
        "18": 78077248,
        "19": 59128983,
        "20": 63025520,
        "21": 48129895,
        "22": 51304566,
        "X": 155270560,
        "Y": 59373566,
    },
    "hg38": {
        "1": 248956422,
        "2": 242193529,
        "3": 198295559,
        "4": 190214555,
        "5": 181538259,
        "6": 170805979,
        "7": 159345973,
        "8": 145138636,
        "9": 138394717,
        "10": 133797422,
        "11": 135086622,
        "12": 133275309,
        "13": 114364328,
        "14": 107043718,
        "15": 101991189,
        "16": 90338345,
        "17": 83257441,
        "18": 80373285,
        "19": 58617616,
        "20": 64444167,
        "21": 46709983,
        "22": 50818468,
        "X": 156040895,
        "Y": 57227415,
    },
    "t2t": {
        "1": 248387328,
        "2": 242696752,
        "3": 201105948,
        "4": 193574945,
        "5": 182045439,
        "6": 172126628,
        "7": 160567428,
        "8": 146259331,
        "9": 150617247,
        "10": 134758134,
        "11": 135127769,
        "12": 133324548,
        "13": 113566686,
        "14": 101161492,
        "15": 99753195,
        "16": 96330374,
        "17": 84276897,
        "18": 80542538,
        "19": 61707364,
        "20": 66210255,
        "21": 45090682,
        "22": 51324926,
        "X": 154259566,
        "Y": 62460029,
    },
}

_CONTIG_LINE = re.compile(r"^##contig=<(.*)>\s*$")


class BuildError(ValueError):
    """The VCF's reference genome is not supported, or its header is inconsistent"""


def header_contigs(vcf_text):
    """{contig: length} from the ##contig lines of a VCF header (contigs without a length are skipped)"""
    contigs = {}
    for line in vcf_text.splitlines():
        if not line.startswith("##"):
            break
        match = _CONTIG_LINE.match(line)
        if not match:
            continue
        fields = dict(
            field.split("=", 1) for field in match.group(1).split(",") if "=" in field
        )
        if "ID" in fields and fields.get("length", "").isdigit():
            contigs[fields["ID"]] = int(fields["length"])
    return contigs


def detect_build(contigs):
    """The build whose main chromosome lengths match the given contigs.

    Returns None when no main chromosome is declared (nothing to go on). Raises BuildError
    when the declared lengths match no supported build, or match different builds."""
    main = {
        name.removeprefix("chr"): length
        for name, length in contigs.items()
        if name.removeprefix("chr") in CONTIG_LENGTHS["hg38"]
    }
    if not main:
        return None
    matches = {
        name: {b for b, lengths in CONTIG_LENGTHS.items() if lengths[name] == length}
        for name, length in main.items()
    }
    builds = set.union(*matches.values())
    if not builds:
        name, length = next(iter(main.items()))
        raise BuildError(
            f"the reference genome could not be recognised (chr{name} length {length:,}); "
            f"pathSTR supports VCFs from {', '.join(BUILD_NAMES.values())}"
        )
    if len(builds) > 1 or any(not m for m in matches.values()):
        raise BuildError(
            "the contig lengths in the header belong to different reference genomes"
        )
    return builds.pop()
