#!/usr/bin/env python3
"""Simulated ECDH key exchange over a simple elliptic curve."""

class Point:
    def __init__(self, x, y, curve=None):
        self.x, self.y, self.curve = x, y, curve
    def __eq__(self, other):
        return isinstance(other, Point) and self.x == other.x and self.y == other.y
    def __repr__(self):
        return f"Point({self.x}, {self.y})" if self.x is not None else "Point(INF)"

INF = Point(None, None)

class Curve:
    """y^2 = x^3 + ax + b (mod p)"""
    def __init__(self, a, b, p, g, n):
        self.a, self.b, self.p = a, b, p
        self.g = Point(g[0], g[1], self)
        self.n = n

    def add(self, P, Q):
        if P == INF: return Q
        if Q == INF: return P
        p = self.p
        if P.x == Q.x and P.y != Q.y: return INF
        if P == Q:
            lam = (3 * P.x * P.x + self.a) * pow(2 * P.y, -1, p) % p
        else:
            lam = (Q.y - P.y) * pow(Q.x - P.x, -1, p) % p
        x = (lam * lam - P.x - Q.x) % p
        y = (lam * (P.x - x) - P.y) % p
        return Point(x, y, self)

    def mul(self, k, P):
        result = INF
        addend = P
        while k:
            if k & 1: result = self.add(result, addend)
            addend = self.add(addend, addend)
            k >>= 1
        return result

# secp256k1-like small curve for testing (prime order)
SMALL_CURVE = Curve(a=0, b=7, p=67, g=(2, 22), n=79)

def key_pair(curve=None, private=None):
    import os
    curve = curve or SMALL_CURVE
    if private is None:
        private = int.from_bytes(os.urandom(4), "big") % (curve.n - 1) + 1
    public = curve.mul(private, curve.g)
    return private, public

def shared_secret(private_key, other_public, curve=None):
    curve = curve or SMALL_CURVE
    return curve.mul(private_key, other_public)

if __name__ == "__main__":
    priv_a, pub_a = key_pair()
    priv_b, pub_b = key_pair()
    secret_a = shared_secret(priv_a, pub_b)
    secret_b = shared_secret(priv_b, pub_a)
    print(f"Alice: priv={priv_a}, pub={pub_a}")
    print(f"Bob:   priv={priv_b}, pub={pub_b}")
    print(f"Shared (Alice): {secret_a}")
    print(f"Shared (Bob):   {secret_b}")
    print(f"Match: {secret_a == secret_b}")

def test():
    c = SMALL_CURVE
    # Key exchange
    priv_a, pub_a = key_pair(c, private=5)
    priv_b, pub_b = key_pair(c, private=7)
    sa = shared_secret(priv_a, pub_b, c)
    sb = shared_secret(priv_b, pub_a, c)
    assert sa == sb
    # Generator * n = INF
    assert c.mul(c.n, c.g) == INF
    # Different keys = different public
    _, pa = key_pair(c, private=3)
    _, pb = key_pair(c, private=4)
    assert pa != pb
    # Identity
    assert c.add(c.g, INF) == c.g
    print("  ecdh_sim: ALL TESTS PASSED")
