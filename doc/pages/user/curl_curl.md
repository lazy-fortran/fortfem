---
title: Curl-curl
---

Nédélec elements of the first kind, orders 1 to 5, on tetrahedra of the unit
cube for

$$ \nabla\times\nabla\times E + E = J, \qquad n\times E = 0 \ \text{on the boundary}, $$

with \(E = (0, 0, \sin(\pi x)\sin(\pi y))\) and
\(J = (0, 0, (2\pi^2 + 1)\sin(\pi x)\sin(\pi y))\). The program samples
\(E_h\) and \(\nabla\times E_h\) after the covariant Piola map and stops unless
both errors decrease with the order.

Output:

```text
{!build/doc-media/curl_curl.txt!}
```

![Field and curl errors against Nédélec order](|media|/output/example/curl_curl/curl_curl_p_convergence.png)

```fortran
{!example/curl_curl/curl_curl.f90!}
```
