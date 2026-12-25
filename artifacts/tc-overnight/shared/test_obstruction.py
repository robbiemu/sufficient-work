"""A fixed blocked coordinate, dependence, and an attainable wider support."""
import numpy as np

from obstruction import obstruction, wider


def main():
    # m=2, k=6. One original right axis is tied up by an activation.
    a = np.eye(2,6)
    b = np.zeros((6,1))
    b[4] = 1
    u = np.zeros_like(a)
    v = u.copy()
    v[:,2] = 1
    v[1,4] = 1
    bad = obstruction(a,b,u,v,1)
    assert bad["zero_delta"] == [0] and bad["in_span"] == [1]
    assert bad["twice_constant"] == "1" and bad["excluded_mask"] == "0x1"
    good = wider(a,b,v-u,1)
    assert good["certified"] and good["response"]["det"] == 1
    a[0,0] = 0
    assert obstruction(a,b,u,v,1)["zero_left"] == [0]
    assert not wider(a,b,v-u,1)["certified"]
    v[1] = a[1]
    u[0] = v[0]
    assert obstruction(a,b,u,v,1)["twice_constant"] == "0"
    a[0,0] = 1
    v[0] = a[0]
    assert obstruction(a,b,u,v,1)["bit"] == 1
    print("fixed masks, strict priority and larger support passed")


if __name__ == "__main__":
    assert __debug__
    main()
