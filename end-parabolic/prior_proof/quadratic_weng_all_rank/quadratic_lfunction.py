"""Rigorous quadratic Dirichlet L-functions for the Weng certificates.

All numerical values are FLINT/Arb balls.  Native Dirichlet L evaluation
can return NaN for a complex interval containing s=1, even for a
nonprincipal character.  Near that point this module uses Taylor
coefficients computed at the exact point 1, together with an explicit
Cauchy remainder.  No sampling or floating-point error estimate is used.
"""

from flint import acb, acb_series, arb, ctx, dirichlet_char, fmpz


def is_fundamental_discriminant(D):
    """Exact criterion for a nontrivial quadratic field discriminant."""
    D = int(D)
    if D in (0, 1):
        return False
    if D % 4 == 1:
        d = D
    elif D % 4 == 0 and (D // 4) % 4 in (2, 3):
        d = D // 4
    else:
        return False
    return all(int(exponent) == 1 for _, exponent in fmpz(abs(d)).factor())


def make_character(D):
    """Return the primitive real character chi_D in Conrey numbering.

    For odd conductor, and for conductor with 2-adic valuation two,
    the label is -1.  For conductor 8t (t odd), the odd local labels
    are -1 and the label modulo 8 is 5 (even) or 3 (odd).  The local
    parity is chosen so the global parity is sign(D).
    """
    D = int(D)
    if not is_fundamental_discriminant(D):
        raise ValueError(f'Not a nontrivial fundamental discriminant: {D}')
    q = abs(D)
    parity = int(D < 0)
    if q % 8:
        label = q - 1
    else:
        t = q // 8
        if not t % 2:
            raise AssertionError('A fundamental discriminant has v_2 <= 3.')
        local_parity = parity ^ int(t % 4 == 3)
        label8 = 3 if local_parity else 5
        label = label8 if t == 1 else label8 + 8 * (
            ((-1 - label8) * pow(8, -1, t)) % t)
    chi = dirichlet_char(q, label)
    assert chi.is_real() and chi.is_primitive() and not chi.is_principal()
    assert int(chi.conductor()) == q and int(chi.parity()) == parity
    assert int(chi.order()) == 2
    return chi


class QuadL:
    """Ball evaluation of L(s,chi_D) and its normalized completion.

    completed_factor(s) is

      C_D(s)/C_D(1),
      C_D(s)=(q/pi)^((s+a)/2) Gamma((s+a)/2) L(s,chi_D).

    Consequently lambda_K(s)=Lambda_Q(s)*completed_factor(s).
    For D<0 the convention for completed Dedekind zeta differs by a
    constant sqrt(q), which cancels in this residue-normalized formula.

    The completion routines are used only where Re(s+a)>0.  They do
    not attempt cancellation of Gamma poles outside that domain.
    """

    def __init__(self, D, taylor_order=64):
        self.D = int(D)
        self.q = abs(self.D)
        self.a = int(self.D < 0)
        self.chi = make_character(self.D)
        self.taylor_order = int(taylor_order)
        if self.taylor_order < 1:
            raise ValueError('Taylor order must be positive.')
        self._taylor = None
        self._taylor_precision = None
        self.L1 = self.chi.l_function(acb(1)).real
        assert self.L1 > 0
        self._log_q_pi = (arb(self.q) / arb.pi()).log()
        b = arb(1 + self.a) / 2
        self.C1 = (b * self._log_q_pi).exp() * b.gamma() * self.L1
        assert self.C1 > 0

    def _coefficients(self):
        if self._taylor is None or self._taylor_precision < ctx.prec:
            order = self.taylor_order
            saved_cap = ctx.cap
            try:
                ctx.cap = max(saved_cap, order)
                series = acb_series([1, 1], prec=order).dirichlet_l(self.chi)
                if series.prec < order:
                    raise ArithmeticError("Dirichlet series truncated before Taylor remainder order")
            finally:
                ctx.cap = saved_cap
            coefficients = [series[j] for j in range(order)]
            assert all(c.is_finite() for c in coefficients)
            self._taylor = coefficients
            self._taylor_precision = ctx.prec
        return self._taylor

    def L(self, s):
        """Enclose L(s,chi_D) on a complex interval.

        For A(t)=sum_{n<=t}chi_D(n), |A(t)|<=q.  Partial summation gives
        |L(s)|<=q|s|/Re(s) on Re(s)>0.  Hence |L(s)|<=3q on the circle
        |s-1|=1/2.  If r bounds |s-1|, the Taylor remainder after N
        coefficients is <=3q(2r)^N/(1-2r).  We use this for r<1/8.
        """
        s = acb(s)
        if s == acb(1):
            return acb(self.L1)
        u = s - 1
        r = u.abs_upper()
        if r < arb(1) / 8:
            coefficients = self._coefficients()
            value = acb(0)
            for c in reversed(coefficients):
                value = value * u + c
            t = 2 * r
            remainder = 3 * self.q * t**self.taylor_order / (1 - t)
            # A disk of radius remainder is contained in this rectangle.
            error = arb(0, remainder.upper())
            return value + acb(error, error)
        if s.contains(1):
            # The caller subdivides uncertified contour segments.
            return acb('nan')
        return self.chi.l_function(s)

    def completed(self, s):
        """Enclose the unnormalized completion C_D(s), Re(s+a)>0."""
        s = acb(s)
        b = (s + self.a) / 2
        return (b * self._log_q_pi).exp() * b.gamma() * self.L(s)

    def completed_factor(self, s):
        return self.completed(s) / self.C1

    def completed_ratio(self, s, t):
        """C_D(s)/C_D(t); residue normalization cancels exactly."""
        return self.completed(s) / self.completed(t)
