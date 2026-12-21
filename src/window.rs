//! Windows: the 15-mer around a site, its acceptor, and its encoding for scoring (task 2.4).
//!
//! A window is the 15 residues centred on the modified residue (7 each side), written with `_` where it runs past
//! either end of the protein. [`window_from_sequence`] cuts it; [`encode`] checks it and turns it into a
//! [`Window`], 15 `u8` codes that index the scoring matrices.
//!
//! # Codes
//!
//! `0..=22` are the cache's residue columns, in the order of [`RESIDUES`] (`ACDEFGHIKLMNPQRSTVWYsty`, the 20 amino
//! acids and the phospho-residues `s t y`); [`residue_index`] is the only symbol-to-index map and takes it from that
//! constant, so it cannot drift from [`crate::data::cache`]. Two more codes never index a matrix column:
//! [`PAD`] (`_`, outside the protein) and [`OTHER`] (a symbol the package accepts but no matrix scores: `X`, `-`,
//! `*`, or any symbol with [`Unrecognised::Ignore`]). Both contribute nothing to a score.
//!
//! The centre slot holds the acceptor as the phospho-residue (`s`, `t` or `y`, codes 20 to 22). The Kinase Library
//! matrices have no column for position 0 (Ser/Thr: -5..-1 and 1..4; Tyr: -5..-1 and 1..5, read from the headers
//! of the 1.8.0 `*_all_log2_matrices.tsv` on 2026-12-21), so the centre is never gathered from a matrix; it chooses
//! the kinase type and, for Ser/Thr, the favorability column. [`slot_of_position`] maps a matrix position to its slot.
//!
//! # Conventions, and where they come from
//!
//! Read on 2026-12-21, read-only, from the installed `kinase-library==1.8.0` (`kinase_library/utils/utils.py`:
//! `sequence_to_substrate`, `sub_binary_matrix`, `substrate_type`; `utils/_global_vars.py`: `valid_aa`,
//! `valid_phos_res`; `objects/core.py`: `Substrate.__init__` and `Substrate.score`). Nothing below is a copy of that
//! code; each line records a convention and the probe that confirmed it (small invented windows, run in a scratch
//! environment):
//!
//! * **Acceptor.** The centre must be S, T or Y in either case, else the package raises. Here: [`WindowError::NotAcceptor`];
//!   a `_` centre is its own reason, [`WindowError::CentrePad`]. A Tyr centre in a Ser/Thr scoring, or the reverse,
//!   is a type mismatch there; here the acceptor chooses the type, so it cannot arise ([`Acceptor::kind`]).
//! * **Alphabet.** The batch route (`PhosphoProteomics(..., drop_invalid_subs=True)`, the parity target) accepts the
//!   20 upper-case amino acids, `s t y`, `X x - _ *` and refuses anything else, **including every other lower-case
//!   letter** (`valid_aa` is case-sensitive; the per-site route upper-cased them: the parity gate found 20 windows
//!   in lower case that the batch route drops), `U`, `B`, `Z`, `J`, `O` and digits. Here those are [`WindowError::InvalidResidue`] by default;
//!   [`Unrecognised::Ignore`] maps them to [`OTHER`] instead (an option the package does not have).
//! * **Zero contribution.** Probed: a window of only `X`, only `-`, or only `_` around S scores exactly like the
//!   others and adds nothing but the centre term; a pad or `X` at a matrix position contributes 0 to the log2 score,
//!   it does not use a column, and is not a penalty. Positions outside the matrices (-7, -6, 5..7) are ignored the
//!   same way.
//! * **Case.** Only `s t y` (and `x`) may be lower case off-centre; `aaaaaaasaaaaaaa` is refused. The centre may be
//!   lower case (`s`, `t`, `y`) and is always taken as the unprimed acceptor. A lower-case `s t y` off-centre is a primed phospho-residue (matrix columns
//!   `s t y`) only when the package is asked for `pp=True`; by default (`pp=False`) it is upper-cased to S, T, Y.
//!   [`EncodeOptions::priming`] is that switch and defaults to the package default, off.
//! * **Length.** The package takes the middle of any odd-length string (and refuses even ones), trimming or padding
//!   to 15. Here a window is exactly 15 characters ([`WindowError::Length`]); trimming and padding are done by
//!   [`window_from_sequence`] from the full sequence, where the site position is known.
//!
//! The open point of spec section 4 (treatment of `_` and invalid residues) is provisionally settled by these probes;
//! the spec asks for the parity test (task 3.4) to settle it, over the whole reference set, not by assumption.

use crate::data::{Kind, RESIDUES};

/// Residues each side of the modified residue in a window.
pub const FLANK: usize = 7;
/// Length of a window: `2 * FLANK + 1`.
pub const WINDOW_LEN: usize = 2 * FLANK + 1;
/// An encoded window: one code per position -7..=7 (see the module docs for the codes).
pub type Window = [u8; WINDOW_LEN];
/// Code of `_`, a position outside the protein. Contributes nothing to a score.
pub const PAD: u8 = 23;
/// Code of a symbol that is accepted but is in no matrix column (`X`, `-`, `*`, or any symbol with
/// [`Unrecognised::Ignore`]). Contributes nothing to a score.
pub const OTHER: u8 = 24;

/// The 15-mer around the 1-based `position` of `sequence`, `flank` residues each side, `_` where the window runs past
/// either end. `position` must lie in the sequence (the caller checks); `sequence` must be ASCII (each byte is one
/// residue; `seq` guarantees it); upper-case in, upper-case out.
pub fn window_from_sequence(sequence: &str, position: u32, flank: usize) -> String {
    debug_assert!(sequence.is_ascii(), "sequences are ASCII (see `seq`)");
    let bytes = sequence.as_bytes();
    let centre = position as i64 - 1;
    let flank = flank as i64;
    (centre - flank..=centre + flank)
        .map(|i| {
            if i < 0 || i >= bytes.len() as i64 {
                '_'
            } else {
                bytes[i as usize] as char
            }
        })
        .collect()
}

/// The index of `c` among the cache's residue columns ([`RESIDUES`]), `None` for any other symbol (including `_`).
/// Case matters: `s`, `t`, `y` are the phospho-residue columns, `S`, `T`, `Y` the unmodified ones.
pub fn residue_index(c: char) -> Option<u8> {
    RESIDUES.find(c).map(|i| i as u8)
}

/// The slot (0..15) of a window for the Kinase Library position `p` (-7..=7, 0 the acceptor), `None` outside it.
pub fn slot_of_position(p: i32) -> Option<usize> {
    if (-(FLANK as i32)..=FLANK as i32).contains(&p) {
        Some((p + FLANK as i32) as usize)
    } else {
        None
    }
}

/// The modified residue at the centre of a window.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Acceptor {
    /// Serine.
    Ser,
    /// Threonine.
    Thr,
    /// Tyrosine.
    Tyr,
}

impl Acceptor {
    /// The acceptor of an encoded window (its centre slot).
    pub fn of(window: &Window) -> Acceptor {
        match window[FLANK] {
            20 => Acceptor::Ser,
            21 => Acceptor::Thr,
            _ => Acceptor::Tyr,
        }
    }
    /// The upper-case residue letter.
    pub fn letter(self) -> char {
        match self {
            Acceptor::Ser => 'S',
            Acceptor::Thr => 'T',
            Acceptor::Tyr => 'Y',
        }
    }
    /// The kinase type that phosphorylates it: S and T by Ser/Thr kinases, Y by Tyr kinases.
    pub fn kind(self) -> Kind {
        match self {
            Acceptor::Ser | Acceptor::Thr => Kind::SerThr,
            Acceptor::Tyr => Kind::Tyrosine,
        }
    }
    fn code(self) -> u8 {
        match self {
            Acceptor::Ser => 20,
            Acceptor::Thr => 21,
            Acceptor::Tyr => 22,
        }
    }
}

/// What to do with a symbol that is neither a residue nor one of `X x - _ *`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Unrecognised {
    /// Refuse the window ([`WindowError::InvalidResidue`]); the package's behaviour.
    #[default]
    Reject,
    /// Encode the symbol as [`OTHER`] (no contribution) and go on.
    Ignore,
}

/// Options of [`encode_with`]. The default is the package's default behaviour.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct EncodeOptions {
    /// Keep lower-case `s`, `t`, `y` off-centre as phospho-residues (the package's `pp=True`). Off: they are
    /// upper-cased to S, T, Y.
    pub priming: bool,
    /// The treatment of unrecognised symbols.
    pub unrecognised: Unrecognised,
}

/// Why a window cannot be encoded. Each has a stable [`WindowError::reason_code`].
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
#[non_exhaustive]
pub enum WindowError {
    /// Not 15 characters.
    #[error("window has {found} characters, not {WINDOW_LEN}")]
    Length {
        /// Characters found.
        found: usize,
    },
    /// The centre is `_`: there is no residue to modify.
    #[error("window centre is '_' (padding), not a residue")]
    CentrePad,
    /// The centre is a residue other than S, T, Y.
    #[error("window centre '{found}' is not S, T or Y")]
    NotAcceptor {
        /// The centre character.
        found: char,
    },
    /// A symbol outside the alphabet (with [`Unrecognised::Reject`]).
    #[error("window has invalid symbol '{found}' at position {offset}")]
    InvalidResidue {
        /// The character.
        found: char,
        /// Its position relative to the centre, -7..=7.
        offset: i32,
    },
}

impl WindowError {
    /// The stable machine-readable code, equal to the codes `sites` already uses for the same cases.
    pub fn reason_code(&self) -> &'static str {
        match self {
            WindowError::Length { .. } => "window_length",
            WindowError::CentrePad => "window_centre_pad",
            WindowError::NotAcceptor { .. } => "window_not_acceptor",
            WindowError::InvalidResidue { .. } => "window_invalid_char",
        }
    }
}

/// Encode a 15-mer with the default options (the package's behaviour).
///
/// # Errors
/// See [`WindowError`].
pub fn encode(window: &str) -> Result<Window, WindowError> {
    encode_with(window, EncodeOptions::default())
}

/// Encode a 15-mer: check its length and acceptor and map each symbol to its code.
///
/// # Errors
/// See [`WindowError`]; the first problem in the order length, centre, then positions -7 to 7 is reported.
pub fn encode_with(window: &str, options: EncodeOptions) -> Result<Window, WindowError> {
    let chars: Vec<char> = window.chars().collect();
    if chars.len() != WINDOW_LEN {
        return Err(WindowError::Length { found: chars.len() });
    }
    let acceptor = match chars[FLANK].to_ascii_uppercase() {
        'S' => Acceptor::Ser,
        'T' => Acceptor::Thr,
        'Y' => Acceptor::Tyr,
        '_' => return Err(WindowError::CentrePad),
        other => return Err(WindowError::NotAcceptor { found: other }),
    };
    let mut out: Window = [PAD; WINDOW_LEN];
    for (slot, &c) in chars.iter().enumerate() {
        out[slot] = if slot == FLANK {
            acceptor.code()
        } else {
            let offset = slot as i32 - FLANK as i32;
            match flank_code(c, options.priming) {
                Some(code) => code,
                None => match options.unrecognised {
                    Unrecognised::Reject => {
                        return Err(WindowError::InvalidResidue { found: c, offset });
                    }
                    Unrecognised::Ignore => OTHER,
                },
            }
        };
    }
    Ok(out)
}

/// The code of an off-centre symbol, `None` if unrecognised.
fn flank_code(c: char, priming: bool) -> Option<u8> {
    match c {
        '_' => Some(PAD),
        'X' | 'x' | '-' | '*' => Some(OTHER),
        's' | 't' | 'y' if priming => residue_index(c),
        // `s t y` without priming are the unmodified S, T, Y; every other lower-case letter is outside the
        // batch route's alphabet.
        's' | 't' | 'y' => residue_index(c.to_ascii_uppercase()),
        c if c.is_ascii_uppercase() => residue_index(c),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::Kind;
    use proptest::prelude::*;

    const A: u8 = 0;

    #[test]
    fn example_plain_window() {
        // A0 C1 D2 E3 F4 G5 H6 | centre S -> 20 | K8 L9 M10 N11 P12 Q13 R14
        let w = encode("ACDEFGHSKLMNPQR").unwrap();
        assert_eq!(w, [0, 1, 2, 3, 4, 5, 6, 20, 8, 9, 10, 11, 12, 13, 14]);
    }

    #[test]
    fn example_n_terminal_padding_at_position_1() {
        let cut = window_from_sequence("SKTAYIAKQRQ", 1, FLANK);
        assert_eq!(cut, "_______SKTAYIAK");
        // K8 T16 A0 Y19 I7 A0 K8
        let w = encode(&cut).unwrap();
        assert_eq!(
            w,
            [PAD, PAD, PAD, PAD, PAD, PAD, PAD, 20, 8, 16, 0, 19, 7, 0, 8]
        );
    }

    #[test]
    fn example_c_terminal_padding_at_last_position() {
        let cut = window_from_sequence("AAAAAAAAT", 9, FLANK);
        assert_eq!(cut, "AAAAAAAT_______");
        let w = encode(&cut).unwrap();
        assert_eq!(
            w,
            [A, A, A, A, A, A, A, 21, PAD, PAD, PAD, PAD, PAD, PAD, PAD]
        );
        assert_eq!(Acceptor::of(&w), Acceptor::Thr);
    }

    #[test]
    fn example_centre_not_acceptor() {
        let e = encode("AAAAAAANAAAAAAA").unwrap_err();
        assert_eq!(e, WindowError::NotAcceptor { found: 'N' });
        assert_eq!(e.reason_code(), "window_not_acceptor");
        // Methionine at position 1 of a protein: the window is rejected, not shifted.
        let e = encode(&window_from_sequence("MKTAYIAKQRQ", 1, FLANK)).unwrap_err();
        assert_eq!(e, WindowError::NotAcceptor { found: 'M' });
    }

    #[test]
    fn example_centre_pad_has_its_own_reason() {
        let e = encode("AAAAAAA_AAAAAAA").unwrap_err();
        assert_eq!(e, WindowError::CentrePad);
        assert_eq!(e.reason_code(), "window_centre_pad");
    }

    #[test]
    fn example_lowercase_centre_and_flanks() {
        let up = encode("AAAAAAASAAAAAAA").unwrap();
        // The batch route refuses lower-case letters other than s t y x (its alphabet is case-sensitive); the
        // per-site route upper-cased them. ptmlink follows the batch route (parity gate, 20 windows).
        assert_eq!(
            encode("aaaaaaasaaaaaaa").unwrap_err(),
            WindowError::InvalidResidue {
                found: 'a',
                offset: -7
            }
        );
        assert_eq!(
            encode("AAAAAAAsAAAAAAA").unwrap(),
            up,
            "a lower-case acceptor is the acceptor"
        );
        assert_eq!(encode("AAAAAAAsAAAAAAx").unwrap()[14], OTHER);
        // a lower-case s/t/y in a flank is an unprimed S (package default pp=False) ...
        let off = encode("AAAAAAsSAAAAAAA").unwrap();
        assert_eq!(off[6], 15);
        // ... and the phospho-residue column with priming on.
        let on = encode_with(
            "AAAAAAsSAAAAAAA",
            EncodeOptions {
                priming: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(on[6], 20);
        assert_eq!(on[7], 20);
        // upper-case S in a flank stays S with priming on
        let on = encode_with(
            "AAAAAASSAAAAAAA",
            EncodeOptions {
                priming: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(on[6], 15);
    }

    #[test]
    fn example_invalid_letter() {
        // U (selenocysteine), B, Z, digits and punctuation are not in the package's alphabet.
        let e = encode("UAAAAAASAAAAAAA").unwrap_err();
        assert_eq!(
            e,
            WindowError::InvalidResidue {
                found: 'U',
                offset: -7
            }
        );
        assert_eq!(e.reason_code(), "window_invalid_char");
        let e = encode("AAAAAAASAAAAAAB").unwrap_err();
        assert_eq!(
            e,
            WindowError::InvalidResidue {
                found: 'B',
                offset: 7
            }
        );
        let lenient = EncodeOptions {
            unrecognised: Unrecognised::Ignore,
            ..Default::default()
        };
        let w = encode_with("UAAAAAASAAAAAAB", lenient).unwrap();
        assert_eq!((w[0], w[14]), (OTHER, OTHER));
    }

    #[test]
    fn example_x_dash_star_are_valid_but_not_scored() {
        let w = encode("XAAAAAASA-AAAA*").unwrap();
        assert_eq!((w[0], w[9], w[14]), (OTHER, OTHER, OTHER));
        assert_eq!(encode("xAAAAAASAAAAAAA").unwrap()[0], OTHER);
    }

    #[test]
    fn example_length() {
        assert_eq!(
            encode("AAAAAAASAAAAAA"),
            Err(WindowError::Length { found: 14 })
        );
        assert_eq!(
            encode("AAAAAAASAAAAAAAA"),
            Err(WindowError::Length { found: 16 })
        );
        assert_eq!(encode(""), Err(WindowError::Length { found: 0 }));
        assert_eq!(
            WindowError::Length { found: 3 }.reason_code(),
            "window_length"
        );
        // a multi-byte character counts as one character, and is invalid
        let e = encode("AAAAAAASAAAAAAé").unwrap_err();
        assert_eq!(
            e,
            WindowError::InvalidResidue {
                found: 'é',
                offset: 7
            }
        );
    }

    #[test]
    fn acceptor_decides_the_kinase_type() {
        let s = encode("AAAAAAASAAAAAAA").unwrap();
        let t = encode("AAAAAAATAAAAAAA").unwrap();
        let y = encode("AAAAAAAYAAAAAAA").unwrap();
        assert_eq!(
            [Acceptor::of(&s), Acceptor::of(&t), Acceptor::of(&y)],
            [Acceptor::Ser, Acceptor::Thr, Acceptor::Tyr]
        );
        assert_eq!(Acceptor::Ser.kind(), Kind::SerThr);
        assert_eq!(Acceptor::Thr.kind(), Kind::SerThr);
        assert_eq!(Acceptor::Tyr.kind(), Kind::Tyrosine);
        assert_eq!(
            [
                Acceptor::Ser.letter(),
                Acceptor::Thr.letter(),
                Acceptor::Tyr.letter()
            ],
            ['S', 'T', 'Y']
        );
    }

    #[test]
    fn residue_index_follows_the_cache_order() {
        for (i, c) in RESIDUES.chars().enumerate() {
            assert_eq!(residue_index(c), Some(i as u8));
        }
        assert_eq!(residue_index('B'), None);
        assert_eq!(residue_index('_'), None);
        assert_eq!(RESIDUES.len(), 23);
    }

    #[test]
    fn slots_cover_minus7_to_plus7() {
        assert_eq!(slot_of_position(-7), Some(0));
        assert_eq!(slot_of_position(0), Some(7));
        assert_eq!(slot_of_position(7), Some(14));
        assert_eq!(slot_of_position(8), None);
        assert_eq!(slot_of_position(-8), None);
    }

    #[test]
    fn cut_keeps_case_and_handles_flank_zero() {
        assert_eq!(window_from_sequence("ACDEFG", 6, 2), "EFG__");
        assert_eq!(window_from_sequence("ACDEFG", 1, 0), "A");
    }

    proptest! {
        #[test]
        fn cut_and_encode_invariants(
            seq in "[ACDEFGHIKLMNPQRSTVWY]{1,40}",
            pick in 0usize..1000,
        ) {
            let pos = pick % seq.len() + 1;
            let cut = window_from_sequence(&seq, pos as u32, FLANK);
            prop_assert_eq!(cut.chars().count(), WINDOW_LEN);
            let b = cut.as_bytes();
            let bytes = seq.as_bytes();
            prop_assert_eq!(b[FLANK], bytes[pos - 1]);
            for (k, &ch) in b.iter().enumerate() {
                let p = pos as i64 - 1 + k as i64 - FLANK as i64;
                let inside = p >= 0 && (p as usize) < bytes.len();
                prop_assert_eq!(ch == b'_', !inside);
                if inside { prop_assert_eq!(ch, bytes[p as usize]); }
            }
            // encoding: succeeds exactly when the centre is S/T/Y; pad only outside; centre preserved
            match encode(&cut) {
                Ok(w) => {
                    prop_assert!(matches!(bytes[pos - 1], b'S' | b'T' | b'Y'));
                    prop_assert!((20..=22).contains(&w[FLANK]));
                    for (k, &code) in w.iter().enumerate() {
                        let p = pos as i64 - 1 + k as i64 - FLANK as i64;
                        let inside = p >= 0 && (p as usize) < bytes.len();
                        prop_assert_eq!(code == PAD, !inside);
                        prop_assert!(code <= PAD);
                    }
                }
                Err(e) => {
                    prop_assert!(!matches!(bytes[pos - 1], b'S' | b'T' | b'Y'));
                    prop_assert_eq!(e, WindowError::NotAcceptor { found: bytes[pos - 1] as char });
                }
            }
        }

        #[test]
        fn encode_never_panics(s in "\\PC{0,20}") {
            let _ = encode(&s);
            let _ = encode_with(&s, EncodeOptions { priming: true, unrecognised: Unrecognised::Ignore });
        }
    }
}
