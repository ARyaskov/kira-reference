# Algorithms

- String interning uses exact equality. Persisted string order reflects first
  occurrence, independent of hash table iteration order.
- Exact lookup uses lower and upper bounds over sorted posting rows. Identifiers,
  feature types, decoded attribute pairs, and aliases share an encoding while
  retaining distinct namespaces. Version-insensitive lookup seeks an identifier
  prefix and then compares the full stem before returning any match.
- Coordinates sort by contig, start, end, and physical row ID. A per-contig prefix
  maximum of end coordinates bounds the left search. Queries perform binary
  searches followed by a candidate scan and exact half-open comparisons.
  Worst-case cost is linear for long enclosing intervals.
- Nearest search walks outward from the query start in the coordinate
  index. Adjacent starts bound the right scan and prefix maximum ends bound
  the left scan. Equal minimum gaps are returned in coordinate order.
- Graph construction resolves forward references, emits both edge directions,
  sorts and deduplicates edges, and rejects cycles via a topological walk.
  Each repeated parent ID produces an edge to each physical segment.
- The CLI planner chooses the first available seed in identifier, coordinate,
  type, attribute, and full-scan order. Remaining predicates are evaluated on
  the candidates. There are no cardinality estimates.
- Projection sorts disjoint exons in genomic order and computes cumulative
  transcript offsets. The reverse-strand transform reverses both the interval
  orientation and the order of emitted blocks.
