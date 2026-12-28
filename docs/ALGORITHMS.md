# Algorithms

- String interning uses exact equality. Persisted string order reflects first
  occurrence, independent of hash table iteration order.
- Exact lookup uses lower and upper bounds over sorted posting rows. Identifiers,
  feature types, decoded attribute pairs, and aliases share an encoding while
  retaining distinct namespaces. Version-insensitive lookup seeks an identifier
  prefix and then compares the full stem before returning any match.
- Coordinates sort by contig, start, end, and physical row ID. Binary searches
  bound candidates to one contig and exclude starts beyond the query. A
  hierarchy of maximum ends over 32-row blocks skips subtrees before exact
  half-open comparisons. One chromosome-wide feature keeps its own leaf
  eligible while unrelated leaves can still be skipped.
- Nearest search walks outward from the query start. Adjacent starts bound
  the right scan, and the max-end tree prunes the left scan using the best gap
  found so far. Equal minimum gaps are returned in coordinate order.
- Graph construction resolves forward references, emits both edge directions,
  sorts and deduplicates edges, and rejects cycles via a topological walk.
  Each repeated parent ID produces an edge to each physical segment.
- The shared planner seeds non-regional queries with the shortest exact
  posting list and uses binary membership checks for the remaining filters.
  Regional queries retain coordinate ordering and use the same membership checks.
- Projection sorts disjoint exons in genomic order and computes cumulative
  transcript offsets. The reverse-strand transform reverses both the interval
  orientation and the order of emitted blocks.
