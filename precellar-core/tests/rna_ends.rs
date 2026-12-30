use precellar_core::ucf::rna_ends::*;
#[test]
fn windows() {
    assert_eq!(ranges(100, 10..95, 4, 1, 3), vec![6..15, 88..99]);
    assert_eq!(ranges(11, 2..10, 4, 1, 3), vec![0..11]);
}
