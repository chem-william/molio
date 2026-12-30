#![no_main]

use libfuzzer_sys::fuzz_target;
use molio::FormatKind;

fuzz_target!(|data: &[u8]| molio_fuzz::read(data, FormatKind::AmberRestart));
