# ont-insertion-locator

Where a construct integrated into a reference genome, and what the inserted
sequence looks like, as seen in ONT long reads.

## Language

**Insertion**:
One integration event of the construct into the genome at a site, described by its breakpoints.
_Avoid_: Integration site (for the event itself), insert

**Insert**:
The construct-derived stretch of a single read lying between its junctions; one read's view of an insertion, possibly truncated by the read's end.
_Avoid_: Insertion (for the per-read sequence), payload

**Junction**:
The place on one read where a genome stretch meets a construct stretch, given as the last genomic base before the construct.
_Avoid_: Breakpoint (for a single read)

**Breakpoint**:
Junctions from several reads that fall together on the same side of an insertion, reported as one genome position.
_Avoid_: Junction (for the clustered call)
