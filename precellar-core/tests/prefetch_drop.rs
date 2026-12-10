use precellar_core::utils::PrefetchIterator;
use std::{sync::mpsc, thread, time::Duration};

#[test]
fn dropping_prefetch_disconnects_a_blocked_producer() {
    let (done, completion) = mpsc::channel();
    let worker = thread::spawn(move || {
        let mut reader = PrefetchIterator::new(0..1_000_000, 1);
        assert_eq!(reader.next(), Some(0));
        drop(reader);
        done.send(()).unwrap();
    });
    completion
        .recv_timeout(Duration::from_secs(2))
        .expect("prefetch drop blocked on its producer");
    worker.join().unwrap();
}
