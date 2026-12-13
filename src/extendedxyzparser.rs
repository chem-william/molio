// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2025 William Bro-Jørgensen
// Copyright (c) 2020 Guillaume Fraux and contributors
//
// See LICENSE at the project root for full text.

use std::collections::BTreeMap;

pub type ExtendedXyzProperties = BTreeMap<String, String>;

pub struct ExtendedXyzParser<'a> {
    line: &'a str,
}
#[derive(Debug, PartialEq)]
enum State {
    /// We're not in a token right now
    Whitespace,
    /// We're building a token, unquoted
    Unquoted,
    /// We're inside a double‐quoted token
    DoubleQuoted,
    /// We're inside a single‐quoted token
    SingleQuoted,
}

impl<'a> ExtendedXyzParser<'a> {
    #[must_use]
    pub fn new(line: &'a str) -> Self {
        ExtendedXyzParser { line }
    }

    /// Splits an input string into tokens, honoring single and double quotes.
    ///
    /// A token is split into key and value at its first `=` outside quotes,
    /// so a quoted key or value can contain `=`. The quotes around a section
    /// are dropped, but a quote of the other kind inside it is kept.
    fn split_tokens(input: &str) -> Vec<Token> {
        let mut tokens = Vec::new();
        let mut current = Token::default();
        let mut state = State::Whitespace;

        for ch in input.chars() {
            match state {
                State::Whitespace => {
                    if ch.is_whitespace() {
                        // skip
                    } else if ch == '"' {
                        state = State::DoubleQuoted;
                    } else if ch == '\'' {
                        state = State::SingleQuoted;
                    } else {
                        state = State::Unquoted;
                        current.push_unquoted(ch);
                    }
                }
                State::Unquoted => {
                    if ch.is_whitespace() {
                        // end token
                        tokens.push(std::mem::take(&mut current));
                        state = State::Whitespace;
                    } else if ch == '"' {
                        state = State::DoubleQuoted;
                    } else if ch == '\'' {
                        state = State::SingleQuoted;
                    } else {
                        current.push_unquoted(ch);
                    }
                }
                State::DoubleQuoted => {
                    if ch == '"' {
                        // end of double‐quoted section
                        state = State::Unquoted;
                    } else {
                        current.push(ch);
                    }
                }
                State::SingleQuoted => {
                    if ch == '\'' {
                        // end of single‐quoted section
                        state = State::Unquoted;
                    } else {
                        current.push(ch);
                    }
                }
            }
        }

        // if we ended while building a token, push it
        if state != State::Whitespace {
            tokens.push(current);
        }

        tokens
    }

    /// Parses a single line of KEY=VALUE and standalone flags into a [`ExtendedXyzProperties`].
    #[must_use]
    pub fn parse(&self) -> ExtendedXyzProperties {
        ExtendedXyzParser::split_tokens(self.line)
            .into_iter()
            // a token without '=' is a boolean flag
            .map(|token| (token.key, token.value.unwrap_or_else(|| "true".to_string())))
            .collect()
    }
}

/// A `KEY=VALUE` token, or a standalone `KEY` flag when `value` is `None`.
#[derive(Default)]
struct Token {
    key: String,
    value: Option<String>,
}

impl Token {
    /// Adds a character from a quoted section, which is always literal.
    fn push(&mut self, ch: char) {
        match &mut self.value {
            Some(value) => value.push(ch),
            None => self.key.push(ch),
        }
    }

    /// Adds a character from outside quotes, where the first `=` starts the value.
    fn push_unquoted(&mut self, ch: char) {
        if ch == '=' && self.value.is_none() {
            self.value = Some(String::new());
        } else {
            self.push(ch);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simple_flags_and_values() {
        let p = ExtendedXyzParser::new(r"Properties=species:S:1:pos:R:3 name='test file' debug");
        let m = p.parse();
        assert_eq!(m["Properties"], "species:S:1:pos:R:3");
        assert_eq!(m["name"], "test file");
        assert_eq!(m["debug"], "true");
    }

    #[test]
    fn quotes_inside_keys_and_values() {
        let parse = |line| ExtendedXyzParser::new(line).parse();

        // a quote of the other kind is part of the value
        assert_eq!(parse(r#"name="'quoted'""#)["name"], "'quoted'");
        assert_eq!(parse(r#"name="'""#)["name"], "'");
        assert_eq!(parse(r#"name='"quoted"'"#)["name"], "\"quoted\"");

        // an '=' inside quotes does not split the key from the value
        let properties = parse(r#""a=b"="x""#);
        assert_eq!(properties.len(), 1);
        assert_eq!(properties["a=b"], "x");
        assert_eq!(parse(r#"a="x=y""#)["a"], "x=y");
    }
}
