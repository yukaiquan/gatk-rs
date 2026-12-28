//! Optical duplicates: the tile and cluster position in the read name, and
//! Picard's `OpticalDuplicateFinder`.
use super::ends::End;
use super::java::integer_key_order;
use std::collections::HashMap;

/// `ReadNameParser.rapidParseInt`: an optional `-` and the digits up to the
/// first character that is not one, with Java's `int` overflow.
fn rapid_parse_int(text: &[u8]) -> Option<i32> {
    let (negative, digits) = match text.first() {
        Some(b'-') => (true, &text[1..]),
        _ => (false, text),
    };
    let mut value = 0i32;
    let mut any = false;
    for &c in digits {
        if !c.is_ascii_digit() {
            break;
        }
        value = value.wrapping_mul(10).wrapping_add(i32::from(c - b'0'));
        any = true;
    }
    any.then(|| {
        if negative {
            value.wrapping_neg()
        } else {
            value
        }
    })
}

/// Tile, x and y from a name of 5 or 7 fields separated by `:`
/// (`ReadNameParser.getLastThreeFields` and the default READ_NAME_REGEX).
pub(super) fn location(name: &[u8]) -> Option<(i16, i32, i32)> {
    let mut tokens = [0i32; 3];
    let mut slot = 3usize;
    let mut fields = 0;
    let mut end = name.len();
    let mut i = name.len();
    // The last three fields, from the end.
    while i > 0 && slot > 0 {
        i -= 1;
        if name[i] == b':' || i == 0 {
            fields += 1;
            let start = if i == 0 { 0 } else { i + 1 };
            slot -= 1;
            tokens[slot] = rapid_parse_int(&name[start..end])?;
            end = i;
        }
    }
    // Count the other fields.
    while i > 0 {
        i -= 1;
        if name[i] == b':' || i == 0 {
            fields += 1;
        }
    }
    if fields == 5 || fields == 7 {
        Some((tokens[0] as i16, tokens[1], tokens[2]))
    } else {
        None
    }
}

fn has_location(end: &End) -> bool {
    end.tile != -1
}

fn close_enough(a: &End, b: &End, distance: i32) -> bool {
    has_location(a)
        && has_location(b)
        && a.read_group == b.read_group
        && a.tile == b.tile
        && a.x.wrapping_sub(b.x).wrapping_abs() <= distance
        && a.y.wrapping_sub(b.y).wrapping_abs() <= distance
}

fn close_enough_short(a: &End, b: &End, distance: i32) -> bool {
    a.x.wrapping_sub(b.x).wrapping_abs() <= distance
        && a.y.wrapping_sub(b.y).wrapping_abs() <= distance
}

/// `findOpticalDuplicates`. `list` holds the ends of one duplicate set (or
/// one orientation of it); `keeper` is the position of the read kept, when it
/// is in `list`.
pub(super) fn find(
    list: &[&End],
    keeper: Option<usize>,
    distance: i32,
    max_set_size: i64,
) -> Vec<bool> {
    let n = list.len();
    let mut flags = vec![false; n];
    if n < 2 || n as i64 > max_set_size {
        return flags;
    }
    let keeper = keeper.filter(|&k| has_location(list[k]));
    if n >= 4 {
        with_graph(list, keeper, distance, flags)
    } else {
        if let Some(k) = keeper {
            for i in 0..n {
                flags[i] = i != k && close_enough(list[k], list[i], distance);
            }
        }
        for i in 0..n {
            if Some(i) == keeper {
                continue;
            }
            for j in i + 1..n {
                if Some(j) == keeper || (flags[i] && flags[j]) {
                    continue;
                }
                if i != j && close_enough(list[i], list[j], distance) {
                    let index = if flags[j] { i } else { j };
                    flags[index] = true;
                }
            }
        }
        flags
    }
}

fn root(parent: &mut [usize], mut node: usize) -> usize {
    let mut top = node;
    while parent[top] != top {
        top = parent[top];
    }
    while node != top {
        let next = parent[node];
        parent[node] = top;
        node = next;
    }
    top
}

/// `getOpticalDuplicatesFlagWithGraph`: clusters of reads within the distance
/// of one another; in each, the read with the smallest x (then y) stays.
fn with_graph(
    list: &[&End],
    keeper: Option<usize>,
    distance: i32,
    mut flags: Vec<bool>,
) -> Vec<bool> {
    let n = list.len();
    let mut groups: HashMap<i32, Vec<usize>> = HashMap::new();
    for (i, end) in list.iter().enumerate() {
        if has_location(end) {
            let key = (i32::from(end.read_group) << 16).wrapping_add(i32::from(end.tile));
            groups.entry(key).or_default().push(i);
        }
    }
    let mut parent: Vec<usize> = (0..n).collect();
    for group in groups.values() {
        for (a, &i) in group.iter().enumerate() {
            for &j in &group[a + 1..] {
                if close_enough_short(list[i], list[j], distance) {
                    let (ri, rj) = (root(&mut parent, i), root(&mut parent, j));
                    if ri != rj {
                        parent[ri] = rj;
                    }
                }
            }
        }
    }
    let cluster: Vec<usize> = (0..n).map(|i| root(&mut parent, i)).collect();
    let mut representative: HashMap<usize, usize> = HashMap::new();
    let keeper_cluster = keeper.map(|k| {
        representative.insert(cluster[k], k);
        cluster[k]
    });
    for index in integer_key_order(n) {
        let assigned = cluster[index];
        match representative.get(&assigned).copied() {
            Some(current) if Some(index) != keeper => {
                let (here, there) = (list[index], list[current]);
                let smaller = here.x < there.x || (here.x == there.x && here.y < there.y);
                if keeper_cluster != Some(assigned) && smaller {
                    flags[current] = true;
                    representative.insert(assigned, index);
                } else {
                    flags[index] = true;
                }
            }
            _ => {
                representative.insert(assigned, index);
            }
        }
    }
    flags
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_of_five_or_seven_fields() {
        assert_eq!(
            location(b"M01:1:FC:1:1101:15589:1331"),
            Some((1101, 15589, 1331))
        );
        assert_eq!(location(b"HWI:1:2:300:40"), Some((2, 300, 40)));
        assert_eq!(location(b"a:b:c:d:2x:3:4y"), Some((2, 3, 4)));
        assert_eq!(location(b"testN:1"), None);
        assert_eq!(location(b"a:b:c:1:2:3"), None);
        assert_eq!(location(b"a:b:x:2:3"), None);
        assert_eq!(location(b":1:2:3:4"), None);
        assert_eq!(location(b"x:1:2:3:4"), Some((2, 3, 4)));
        assert_eq!(location(b"1:2:3:4:"), None);
        assert_eq!(location(b"a:b:70000:1:2"), Some((70000u32 as i16, 1, 2)));
    }

    fn end(tile: i16, x: i32, y: i32) -> End {
        End {
            tile,
            x,
            y,
            read_group: 0,
            ..End::default()
        }
    }

    #[test]
    fn graph_keeps_smallest_position_of_each_cluster() {
        let ends = [
            end(1, 500, 500),
            end(1, 10, 10),
            end(1, 60, 60),
            end(1, 5000, 5000),
        ];
        let list: Vec<&End> = ends.iter().collect();
        assert_eq!(
            find(&list, Some(3), 100, 300000),
            vec![false, false, true, false]
        );
        assert_eq!(
            find(&list, Some(1), 100, 300000),
            vec![false, false, true, false]
        );
        assert_eq!(
            find(&list, Some(2), 100, 300000),
            vec![false, true, false, false]
        );
        let few: Vec<&End> = ends[..3].iter().collect();
        assert_eq!(find(&few, Some(0), 100, 300000), vec![false, false, true]);
        assert_eq!(find(&list, Some(0), 100, -1), vec![false; 4]);
    }
}
