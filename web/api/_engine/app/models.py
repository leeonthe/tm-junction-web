"""API response schemas (pydantic). Mirrors vault `02 Data/Data Model and Schema.md`."""

from __future__ import annotations

from pydantic import BaseModel

# What this build of the engine can do, sent with every analysis and on /health.
#
# A deployed engine older than the frontend answers every request happily and silently
# omits whatever it does not implement: a pre-fold engine returns TP53's 25 accessions as
# 25 transcripts, and the page renders them as if that were the current answer. That is
# indistinguishable, from the outside, from the feature being broken — it cost two rounds
# of "not fixed yet" on tickets 27 and 27.1. Naming the capabilities lets the client say
# which it is.
FEATURES = [
    "fold_identical_accessions",   # 27: one transcript per molecule, not per accession
    "variant_labels",              # 27.1: NCBI's "transcript variant N" per transcript
    "pan_variant",                 # 25: one pair for every variant of the gene
    "primer_qc",                   # 30: GET /qc — hairpin/self-dimer Tm for browser-designed oligos
    "transcript_sequences",        # 25.b: GET /sequences — sibling mRNAs for the browser's whole-transcript designer
    "noncoding_transcripts",       # NR_ (non-coding RNA) transcripts analyzed alongside NM_
    "multi_species",               # species= on /gene and /suggest_genes; accessions of any supported species
    "single_exon_pairs",           # a one-exon transcript gets a pair inside its exon (flag SAME_EXON)
    "transcript_exclusion",        # exclude= on /analyze: design against the transcripts the user keeps
    "custom_transcripts",          # GET /custom_transcripts — existing RefSeq transcripts, exon by exon, for the Custom sequence mode
]


class Exon(BaseModel):
    order: int
    begin: int              # genomic, on the gene's reference assembly (GeneInfo.assembly)
    end: int
    length: int
    tx_begin: int           # 1-based position in the mRNA
    tx_end: int
    cds: str                # "5utr" | "cds" | "3utr" | "noncoding"
    gc: float               # GC % of the exon
    unique_sites: int       # target-specific primer windows in this exon (0 = shared)


class UniqueRegionOut(BaseModel):
    """The stretch of an exon that distinguishes this transcript — the sequence no sibling
    carries. This is the isoform difference itself, NOT the wider envelope of positions a
    k-nt primer could be placed at (a window is specific as soon as it overlaps the
    difference, so that envelope runs up to k-1 nt wider on each side and reads as far more
    unique sequence than exists)."""
    exon_order: int
    window_count: int          # k-mer windows placeable here; a primer count, not a length
    side: str
    begin: int | None = None   # genomic start of the distinguishing sequence
    end: int | None = None     # genomic end (the graph highlights exactly this)
    tx_begin: int | None = None  # 1-based mRNA start of the distinguishing sequence
    tx_end: int | None = None    # 1-based mRNA end
    uniq_len: int | None = None  # its length in nt
    # Where a target-specific k-mer window may START, as 1-based inclusive mRNA ranges.
    #
    # This is the engine's own specificity test, published so a client can design primers
    # against exactly it: an oligo is specific iff it fully CONTAINS one of these windows,
    # because a window absent from every sibling makes any oligo containing it absent too.
    # Sent as runs rather than positions — they are contiguous, and a long unique region
    # would otherwise ship hundreds of integers to say one thing.
    window_starts: list[list[int]] = []


class JunctionOut(BaseModel):
    donor_order: int
    acceptor_order: int
    label: str


class PrimerOut(BaseModel):
    seq: str
    tm: float
    gc: float
    length: int
    kind: str
    role: str
    anchor: str
    hairpin_tm: float = 0.0
    homodimer_tm: float = 0.0
    qc_pass: bool = True
    tx_start: int = 0        # 0-based binding-site start in the mRNA (for the cDNA view)


class PrimerDesignOut(BaseModel):
    tier: str
    mechanism: str
    forward: PrimerOut | None = None
    reverse: PrimerOut | None = None
    amplicon_len: int | None = None
    delta_tm: float | None = None
    confidence: str
    excluded_siblings: list[str] = []
    flags: list[str] = []
    tm_method: str = "primer3"
    pair_dimer_tm: float | None = None


class TranscriptVerdict(BaseModel):
    accession: str
    # NCBI's isoform designation, e.g. "transcript variant 5". None when NCBI names no
    # variant, which is the mono-isoform case: nothing to distinguish it from.
    variant: str | None = None
    # Other accessions whose RNA is byte-identical to this one — RefSeq mints several
    # accessions for one molecule (TP53 has 25 for 13 sequences). They are the SAME
    # transcript, so they are folded into this verdict and named here rather than compared
    # against it: no primer can distinguish sequences that do not differ.
    same_sequence_accessions: list[str] = []
    # The folded accessions' own variant designations, aligned with the list above. NCBI
    # can name the SAME molecule two different variants (ticket 32's premise), so a folded
    # row must be able to show both names, not just the representative's.
    same_sequence_variants: list[str | None] = []
    # Set when NCBI's annotation has not placed this (NR) record on the reference yet and its exon
    # coordinates are those of the model it replaced — verified exon for exon; see
    # ncbi._place_unplaced_nr. Names that model, so the page can say where the coordinates
    # came from.
    placed_via: str | None = None
    is_mane: bool
    tier: str                       # CONVENTIONAL | NEEDS_EEJ | NO_SINGLE_UNIQUE_JUNCTION
    amplifiable: bool
    needs_eej: bool
    unique_regions: list[UniqueRegionOut] = []
    unique_junctions: list[JunctionOut] = []
    recommended_junction: JunctionOut | None = None
    structurally_contained: bool    # structural annotation ONLY: every exon overlaps an exon of one sibling
    exons: list[Exon] = []
    # Orange target exons (1-based): a 7c conventional pair [forward, reverse], or the single
    # conventional exon of a junction+exon combo. No sibling carries the whole combination.
    amplify_exon_pair: list[int] | None = None
    # Two-junction combo: the two EEJ locations [[d1,a1],[d2,a2]] that together isolate the
    # transcript (shown magenta). Present only for that rescue case.
    combo_junctions: list[list[int]] | None = None


class PanVariantOut(BaseModel):
    """One pair for the whole gene: total expression rather than one isoform.

    The complement of every other design here — it must amplify as MANY transcripts as
    possible, at ONE product size (a second size is a second band, and an unquantifiable
    assay), across at least two exons. `covered` names the transcripts it is verified to
    amplify at `amplicon_len`; `uncovered` names the ones it does not, rather than leaving
    the reader to work out which of the gene's isoforms this "all-variant" pair misses.
    """
    forward: PrimerOut | None = None
    reverse: PrimerOut | None = None
    amplicon_len: int                # identical in every covered transcript
    covered: list[str] = []
    uncovered: list[str] = []
    reference: str = ""              # whose exon numbering `exons` refers to
    exons: list[int] = []            # the two exons the primers sit in, 1-based
    flags: list[str] = []


class ExcludedTranscript(BaseModel):
    """A transcript the user set aside. Not a sibling: nothing is designed to avoid it, no
    whole-transcript pair is credited with it, and no verdict is given for it. Listed so the
    page can show it dimmed, with its exons on the graphs, and offer it back."""
    accession: str
    variant: str | None = None
    is_mane: bool = False
    exons: list[Exon] = []
    same_sequence_accessions: list[str] = []
    same_sequence_variants: list[str | None] = []
    # False when it was not asked for by name but is byte-identical to one that was: the
    # same molecule cannot be half in and half out of the comparison.
    requested: bool = True


class GeneSummary(BaseModel):
    # Distinct transcript sequences, not accessions — NM and NR together. The name predates
    # NR support and stays because clients read it; nr_count says how many of them are NR.
    nm_count: int
    nr_count: int = 0               # of nm_count, the non-coding (NR_) ones
    merged_accession_count: int = 0  # accessions folded into another's identical sequence
    conventional_count: int
    needs_eej_count: int
    hard_case_count: int
    structurally_contained_count: int
    excluded_count: int = 0         # transcripts set aside by the user (see AnalyzeResponse.excluded)


class GeneInfo(BaseModel):
    gene_id: str
    symbol: str               # NCBI's official spelling: GAPDH, Gapdh (mouse), gapdh (zebrafish)
    description: str
    # The reference assembly every coordinate here is on — GRCh38, GRCm39, GRCr8, R64, … —
    # read from NCBI's placement, so it follows a species to its next assembly by itself.
    assembly: str = "GRCh38"
    chromosome: str = ""      # e.g. "12", "X"; fly "2R"; yeast "VII"
    # Whose gene it is. The defaults are what every response meant before species support.
    species: str = "human"            # the API's species slug (species.py)
    organism: str = "Homo sapiens"    # scientific name
    common_name: str = "Human"
    tax_id: str = "9606"              # NCBI Taxonomy id the gene was looked up under
    # Genomic strand the gene is transcribed from: "+", "-", or "" when NCBI does not say.
    # On a minus-strand gene the mRNA runs right-to-left across the genomic exon graph.
    strand: str = ""


class AnalyzeResponse(BaseModel):
    target_accession: str
    gene: GeneInfo
    target_verdict: TranscriptVerdict
    primer_design: PrimerDesignOut
    target_mrna: str = ""            # target transcript mRNA (for the cDNA sequence view)
    transcripts: list[TranscriptVerdict]
    summary: GeneSummary
    # Whole-transcript amplification (total-expression assay): ranked pair options, most
    # variants covered first. pan_variant stays as options[0] for older clients.
    pan_variant: PanVariantOut | None = None
    pan_variant_options: list[PanVariantOut] = []
    # Transcripts the user excluded from the comparison — every design above was made as if
    # the gene did not have them. Empty unless `exclude` was given.
    excluded: list[ExcludedTranscript] = []
    meta: dict


class GeneExonOut(BaseModel):
    order: int              # 1-based, by genomic position (left→right on the alignment axis)
    begin: int             # genomic, on GeneInfo.assembly
    end: int


class GeneTranscriptOut(BaseModel):
    accession: str
    variant: str | None = None      # NCBI's "transcript variant N"; None = mono-isoform
    # Other accessions with the identical exon structure — the same molecule under another
    # accession. Folded by structure, not sequence — identical exons splice to one mRNA.
    same_structure_accessions: list[str] = []
    same_structure_variants: list[str | None] = []   # aligned; see TranscriptVerdict
    placed_via: str | None = None                    # see TranscriptVerdict
    is_mane: bool
    exon_count: int
    length: int            # total mRNA length in nt (sum of exon lengths)
    cds_begin: int | None = None   # 1-based mRNA CDS bounds, or None (non-coding)
    cds_end: int | None = None
    exons: list[GeneExonOut] = []


class GeneLookupResponse(BaseModel):
    """Gene-name → transcript reference: the NM/NR variants and their exon alignment, WITHOUT
    amplifiability classification. A pick-your-transcript step ahead of /analyze."""
    gene: GeneInfo
    transcripts: list[GeneTranscriptOut]


class CustomTranscriptOut(BaseModel):
    """One existing RefSeq transcript as the Custom sequence mode takes it: its exon
    sequences in transcript (5'->3') order. That mode aligns by sequence and never reads a
    coordinate, so the exons themselves are the whole of what it needs — and the one thing
    the browser cannot get from the record on its own."""
    accession: str
    variant: str | None = None
    is_mane: bool = False
    # Accessions folded into this one: byte-identical sequence and structure, one molecule.
    same_sequence_accessions: list[str] = []
    exons: list[str] = []
    # False when NCBI's exon lengths do not add up to the record's sequence; `exons` is then
    # the whole sequence as one piece, and the client says so.
    structure_ok: bool = True


class CustomTranscriptsResponse(BaseModel):
    gene: GeneInfo
    transcripts: list[CustomTranscriptOut]


class ErrorResponse(BaseModel):
    error: str
    message: str
