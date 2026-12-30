//! Compare warmed query plans, buffered slices and checked exact ID indexes.
use kira_reference::{FeatureId, Interval, Lookup, ReferenceDb, ReferenceScope, is_transcript};
use serde_json::{Value, json};
use std::{hint::black_box, thread, time::Instant};

fn measure(count: usize, workers: usize, query: impl Fn(usize) -> u64 + Sync) -> Value {
    for i in 0..count.min(128) {
        black_box(query(i));
    }
    let mut elapsed = Vec::with_capacity(count);
    let mut checksum = 0u64;
    let start = Instant::now();
    thread::scope(|scope| {
        let handles: Vec<_> = (0..workers)
            .map(|worker| {
                let query = &query;
                scope.spawn(move || {
                    let mut samples = Vec::with_capacity(count.div_ceil(workers));
                    let mut sum = 0u64;
                    for i in (worker..count).step_by(workers) {
                        let t = Instant::now();
                        let value = black_box(query(i));
                        samples.push(t.elapsed().as_nanos() as u64);
                        sum = sum.wrapping_add(value.rotate_left((i % 64) as u32));
                    }
                    (samples, sum)
                })
            })
            .collect();
        for handle in handles {
            let (samples, sum) = handle.join().unwrap();
            elapsed.extend(samples);
            checksum = checksum.wrapping_add(sum);
        }
    });
    let duration = start.elapsed();
    elapsed.sort_unstable();
    let pct = |p: usize| elapsed[(count * p).div_ceil(100) - 1];
    json!({"workers": workers, "count": count, "checksum": checksum,
           "p50_ns": pct(50), "p95_ns": pct(95), "p99_ns": pct(99),
           "queries_per_s": (count as f64 / duration.as_secs_f64()) as u64})
}

fn fold(ids: impl Iterator<Item = FeatureId>) -> u64 {
    ids.fold(0_u64, |v, id| v.wrapping_mul(131).wrapping_add(id.0 + 1))
}

#[cfg(feature = "kv")]
fn probe(db: &ReferenceDb) -> Value {
    use kira_kv_engine::IndexBuilder;
    use std::collections::{BTreeMap, HashMap};
    let start = Instant::now();
    let production = db.exact_index(None).unwrap();
    let production_us = start.elapsed().as_micros();
    let start = Instant::now();
    let mut groups = BTreeMap::<&str, Vec<FeatureId>>::new();
    for id in db.features().unwrap() {
        for key in db.feature(id).unwrap().values("ID") {
            groups.entry(key.unwrap()).or_default().push(id);
        }
    }
    let keys: Vec<_> = groups.keys().copied().collect();
    let group_us = start.elapsed().as_micros();
    let start = Instant::now();
    let index = IndexBuilder::new()
        .with_lean_mph(true)
        .build_index_ref(&keys)
        .unwrap();
    let mut slots = vec![("", &[][..]); index.slot_capacity()];
    for (&key, ids) in &groups {
        let slot = index.lookup(key.as_bytes()).unwrap();
        assert!(slots[slot].0.is_empty());
        slots[slot] = (key, ids.as_slice());
    }
    let mph_us = start.elapsed().as_micros();
    let start = Instant::now();
    let map: HashMap<_, _> = groups
        .iter()
        .map(|(&key, ids)| (key, ids.as_slice()))
        .collect();
    let map_us = start.elapsed().as_micros();
    let verified = |key: &str| {
        index
            .lookup_verified(key.as_bytes(), |i, k| slots[i].0.as_bytes() == k)
            .map_or(&[][..], |i| slots[i].1)
    };
    let mut queries = Vec::new();
    for &key in &keys {
        queries.push(key.to_owned());
        queries.push(format!("__absent__{key}"));
    }
    for key in &queries {
        let actual = db
            .lookup(Lookup::Id(key))
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(actual, production.lookup(key));
        assert_eq!(actual, verified(key));
        assert_eq!(actual, map.get(key.as_str()).copied().unwrap_or(&[]));
    }
    let key = |i: usize| queries[i % queries.len()].as_str();
    let count = queries.len() * 16;
    let native = measure(count, 1, |i| {
        fold(db.lookup(Lookup::Id(key(i))).unwrap().map(Result::unwrap))
    });
    let hash = measure(count, 1, |i| {
        fold(map.get(key(i)).copied().unwrap_or(&[]).iter().copied())
    });
    let exact = measure(count, 1, |i| {
        fold(production.lookup(key(i)).iter().copied())
    });
    assert_eq!(native["checksum"], exact["checksum"]);
    let mph = measure(count, 1, |i| fold(verified(key(i)).iter().copied()));
    assert_eq!(native["checksum"], hash["checksum"]);
    assert_eq!(native["checksum"], mph["checksum"]);
    json!({"keys": keys.len(),"group_us":group_us,"mph_build_us":mph_us, "hash_build_us":map_us,
        "mph_serialized_bytes":index.to_bytes().unwrap().len(),"slot_bytes":std::mem::size_of_val(slots.as_slice()),
        "exact":exact,"exact_build_us":production_us, "native":native,"hash":hash,"mph":mph})
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args_os().nth(1).ok_or("expected chr22 KREF")?;
    let open = Instant::now();
    let db = ReferenceDb::open_auto(&path, 1 << 30)?;
    let mut report = json!({"open_us":open.elapsed().as_micros()});
    let ids = db.classified(is_transcript)?;
    let mut inputs = Vec::new();
    for id in ids {
        let row = db.feature(id)?;
        let gene = row.values("gene_id").next().ok_or("missing gene_id")??;
        let begin = row.interval.start();
        let span = Interval::new(begin, begin + 100)?;
        if span.end() > db.sequence_len(row.contig)? {
            return Err("probe requires 100 sequence bases from each transcript start".into());
        }
        inputs.push((gene, row.contig, span));
    }
    if inputs.is_empty() {
        return Err("probe requires at least one transcript".into());
    }
    let plan = |i: usize| {
        let (value, contig, span) = inputs[(i * 7919) % inputs.len()];
        db.plan(
            [
                Lookup::Type("exon"),
                Lookup::Attribute {
                    key: "gene_id",
                    value,
                },
            ],
            Some((contig, span)),
        )
        .unwrap()
    };
    let mut seeds = std::collections::BTreeMap::new();
    for i in 0..inputs.len() {
        let query = plan(i);
        *seeds.entry(query.seed()).or_insert(0usize) += 1;
    }
    report["seeds"] = json!(seeds);
    #[cfg(feature = "current")]
    {
        report["seed_rows"] = json!(
            (0..inputs.len())
                .map(|i| plan(i).seed_rows().unwrap())
                .sum::<usize>()
        );
    }
    let workload = |i| fold(plan(i).execute().unwrap().map(Result::unwrap));
    let results: Vec<_> = [1, 2, 4, 8]
        .into_iter()
        .map(|n| measure(inputs.len() * 3, n, workload))
        .collect();
    assert!(
        results
            .iter()
            .all(|v| v["checksum"] == results[0]["checksum"])
    );
    report["compound"] = json!(results);
    let open = Instant::now();
    let seq = ReferenceDb::open_subset(&path, 1 << 30, ReferenceScope::Sequence)?;
    report["subset_open_us"] = json!(open.elapsed().as_micros());
    let spans = |seq: &ReferenceDb| {
        measure(inputs.len(), 1, |i| {
            let (_, name, span) = inputs[i];
            let mut bases = [0; 100];
            seq.copy_sequence(name, span, &mut bases[..]).unwrap();
            bases.into_iter().map(u64::from).sum()
        })
    };
    report["uncached"] = spans(&seq);
    #[cfg(feature = "current")]
    {
        report["cached"] = spans(&seq.with_sequence_cache(8 << 20)?);
        assert_eq!(report["cached"]["checksum"], report["uncached"]["checksum"]);
    }
    #[cfg(feature = "kv")]
    {
        report["id_index"] = probe(&db);
    }
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}
