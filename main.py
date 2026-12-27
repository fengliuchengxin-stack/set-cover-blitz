import sys

sys.setrecursionlimit(10000)


def solve_one(universe_size, masks):
    full = (1 << universe_size) - 1

    # Drop empty and duplicate sets.
    masks = list({m for m in masks if m})
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if full == 0:
        return 0

    # Keep only maximal sets: a set contained in another is never useful
    # when every set costs the same.
    masks.sort(key=lambda m: -bin(m).count("1"))
    maximal = []
    for m in masks:
        if not any(m | kept == kept for kept in maximal):
            maximal.append(m)
    masks = maximal

    # Sets covering each element.
    covering = [[] for _ in range(universe_size)]
    for i, m in enumerate(masks):
        mm = m
        while mm:
            low = mm & -mm
            covering[low.bit_length() - 1].append(i)
            mm ^= low

    # Greedy upper bound (a few deterministic tie-break variants).
    def greedy(order):
        uncovered = full
        count = 0
        while uncovered:
            best = max(order, key=lambda i: bin(masks[i] & uncovered).count("1"))
            gain = masks[best] & uncovered
            if not gain:
                return 10 ** 9
            uncovered &= ~masks[best]
            count += 1
        return count

    base_order = list(range(len(masks)))
    best_answer = greedy(base_order)
    best_answer = min(best_answer, greedy(base_order[::-1]))

    max_set_size = max(bin(m).count("1") for m in masks)

    # For the packing lower bound: elements that share a set with e.
    neighbours = [0] * universe_size
    for e in range(universe_size):
        nb = 0
        for i in covering[e]:
            nb |= masks[i]
        neighbours[e] = nb

    def lower_bound(uncovered):
        # Size bound.
        remaining = bin(uncovered).count("1")
        bound = -(-remaining // max_set_size)
        # Packing bound: greedily pick uncovered elements no two of which
        # can be covered by one set; each needs its own set.
        pool = uncovered
        packing = 0
        while pool:
            low = pool & -pool
            e = low.bit_length() - 1
            packing += 1
            pool &= ~neighbours[e]
        return max(bound, packing)

    seen = {}

    def search(uncovered, depth):
        nonlocal best_answer
        if not uncovered:
            if depth < best_answer:
                best_answer = depth
            return
        if depth + lower_bound(uncovered) >= best_answer:
            return
        prev = seen.get(uncovered)
        if prev is not None and prev <= depth:
            return
        seen[uncovered] = depth

        # Branch on the uncovered element with the fewest covering sets.
        chosen = None
        chosen_options = None
        mm = uncovered
        while mm:
            low = mm & -mm
            e = low.bit_length() - 1
            options = covering[e]
            if chosen_options is None or len(options) < len(chosen_options):
                chosen = e
                chosen_options = options
                if len(options) <= 1:
                    break
            mm ^= low

        # Try the options that cover the most still-uncovered elements first.
        ordered = sorted(
            chosen_options,
            key=lambda i: -bin(masks[i] & uncovered).count("1"),
        )
        for i in ordered:
            search(uncovered & ~masks[i], depth + 1)

    search(full, 0)
    return best_answer


def main():
    data = list(map(int, sys.stdin.buffer.read().split()))
    if not data:
        return
    pos = 0
    t = data[pos]
    pos += 1
    out = []
    for _ in range(t):
        if pos >= len(data):
            break
        universe_size = data[pos]
        m = data[pos + 1]
        pos += 2
        masks = []
        for _ in range(m):
            k = data[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << data[pos]
                pos += 1
            masks.append(mask)
        out.append(str(solve_one(universe_size, masks)))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
