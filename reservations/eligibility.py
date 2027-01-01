"""Check the domain of each comparison before indexing a power curve."""
def crossing(curve, threshold=.8):
    return next((i for i, p in enumerate(curve, 1) if p >= threshold), None)


def check_row(choice, result):
    if choice is None:
        if result is not None:
            raise ValueError("Held-out detection without a reservation")
        return "unreserved"
    if result is None:
        raise ValueError("Missing held-out result for a reserved design")
    b, k = choice[:2]
    curve = result["allpower"]
    if not 1 <= b <= len(curve) or (b, k) != (result["B"], result["k"]):
        raise ValueError("Invalid locked plan")
    if result["B80"] != crossing(curve):
        raise ValueError("Inconsistent observed crossing")
    return "observed" if result["B80"] is not None else "unreached"


if __name__ == "__main__":
    assert check_row(None, None) == "unreserved"
    r = dict(B=3, k=4, B80=None, allpower=[.3, .5, .799])
    assert check_row([3, 4], r) == "unreached"
    r.update(B80=2, allpower=[.79, .8, .75])
    assert check_row([3, 4], r) == "observed"
    for invalid in [0, -1, 4]:
        try:
            check_row([invalid, 4], dict(r, B=invalid))
        except ValueError:
            continue
        raise RuntimeError("Out-of-range budget accepted")
    print("Reservation checks passed")
