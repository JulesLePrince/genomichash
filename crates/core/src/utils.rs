pub fn base_packed_to_char(base: u8) -> char {
    return match base {
        0b00 => 'A',
        0b01 => 'C',
        0b10 => 'T',
        0b11 => 'G',
        _ => '_',
    }
}

pub fn base_char_to_packed(base: u8) -> u8 {
    return ((base as u8) & 6) >> 1;
}
