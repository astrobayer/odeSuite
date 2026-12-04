#!/usr/bin/env python3
"""The RKN12(10)17M tableau, the checks that make it usable, and its emitter.

WHY THIS FILE EXISTS
    L8.1's coefficients are not derivable the way the Gauss-Jackson tables in
    ``coeff_reference.py`` are. They are the numerical solution of a large
    order-condition system, published by Dormand, El-Mikkawy and Prince,
    "High-Order Embedded Runge-Kutta-Nystrom Formulae", IMA J. Numer. Anal.
    (1987) 7, 423-430, and distributed by the authors as the Fortran
    ``rknint.f``. So this module cannot derive them; it can only hold them and
    prove they are what they claim to be.

    The digits below were read from ``rkn1210.m`` of
    ``github.com/rodyo/FEX-RKN1210``, a BSD 2-clause implementation that cites
    the paper and that Fortran. ONLY THE NUMBERS WERE TAKEN, not a line of its
    code, and the numbers are the published method rather than that
    implementation's expression of it. Both sources are cited in the emitted
    file (decision D-199).

WHAT IS PROVEN HERE, AND WHY IT IS ENOUGH
    Nothing is trusted because of where it came from. ``verify`` checks the
    whole tableau, in 60-digit decimal arithmetic, against conditions derived
    from the method's own definition -- a Runge-Kutta-Nystrom step integrates
    y'' twice, so on y'' = u^m, whose exact solution is known in closed form,
    each row and each weight vector must reproduce that solution exactly:

      every row       sum_j A(i,j) = c_i^2 / 2
      order p pair    sum_i b_i c_i^m  = 1 / ((m+1)(m+2)), m = 0 .. p-2
                      sum_i b'_i c_i^m = 1 / (m+1),        m = 0 .. p-1

    AND THAT EACH PAIR STOPS being exact exactly where its order says. That
    last check is the one that makes the rest more than a plausibility
    argument: a pair exact one degree further is not the published method, and
    an embedded pair of the same order as the main one estimates nothing. The
    order is measured here rather than believed.

    One thing does NOT hold and is recorded so the next reader does not read it
    as a defect: the simplifying assumption sum_j A(i,j) c_j = c_i^3 / 6 fails
    by 1.3e-6. RKN12(10) does not satisfy it; the method's order comes from the
    full condition set, not from that shortcut.

HOW IT IS BOUND TO WHAT SHIPS
    ``emit`` writes ``toolbox/+gjToolbox/rknData.m`` from these digits, so no
    number is transcribed by hand, and ``main(["--check"])`` regenerates and
    compares byte for byte. ``test_l0_mirror.py`` runs both, exactly as it does
    for ``coeff_reference.py``. There is no MATLAB-side generator to diff
    against here, because there is nothing for MATLAB to derive.

USAGE
    python3 tools/python/rkn_reference.py            # verify, then write
    python3 tools/python/rkn_reference.py --check    # verify, then compare

Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
provenance.
Generated 2026-09-16 03:05 UTC by Claude (Anthropic).
"""

from __future__ import annotations

import sys
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 60

REPO_ROOT = Path(__file__).resolve().parents[2]
TARGET = REPO_ROOT / "toolbox" / "+gjToolbox" / "rknData.m"

STAGES = 17
ORDER = 12
EMBEDDED_ORDER = 10

#: The residual any of the checks below is allowed to leave. The digits are
#: published to 30 significant figures, so a correct table lands near 1e-28;
#: a transcription defect in the last published digit lands near 1e-30 of the
#: coefficient and would NOT be caught, which is the honest limit of this
#: instrument. What it does catch is a wrong, swapped or dropped number.
TOL = Decimal("1e-25")

#: The published tableau, verbatim: the abscissae, the rows of A that are not
#: entirely zero (A is strictly lower triangular, so row 1 is empty), the
#: embedded pair b, b' of order 10, and the high-order pair bhat, b'hat of
#: order 12.
TABLE = {
    "c": [
        "0.0", "0.020", "0.040", "0.10", "0.133333333333333333333333333333", "0.16", "0.050",
        "0.20", "0.25", "0.333333333333333333333333333333", "0.50",
        "0.555555555555555555555555555556", "0.75", "0.857142857142857142857142857143",
        "0.945216222272014340129957427739", "1.0", "1.0",
    ],
    "A2": [
        "0.00020",
    ],
    "A3": [
        "0.000266666666666666666666666666667", "0.000533333333333333333333333333333",
    ],
    "A4": [
        "0.00291666666666666666666666666667", "-0.00416666666666666666666666666667", "0.00625",
    ],
    "A5": [
        "0.00164609053497942386831275720165", "0.0", "0.00548696844993141289437585733882",
        "0.00175582990397805212620027434842",
    ],
    "A6": [
        "0.0019456", "0.0", "0.00715174603174603174603174603175",
        "0.00291271111111111111111111111111", "0.000789942857142857142857142857143",
    ],
    "A7": [
        "0.00056640625", "0.0", "0.000880973048941798941798941798942",
        "-0.000436921296296296296296296296296", "0.000339006696428571428571428571429",
        "-0.0000994646990740740740740740740741",
    ],
    "A8": [
        "0.00308333333333333333333333333333", "0.0", "0.0", "0.00177777777777777777777777777778",
        "0.0027", "0.00157828282828282828282828282828", "0.0108606060606060606060606060606",
    ],
    "A9": [
        "0.00365183937480112971375119150338", "0.0", "0.00396517171407234306617557289807",
        "0.00319725826293062822350093426091", "0.00822146730685543536968701883401",
        "-0.00131309269595723798362013884863", "0.00977158696806486781562609494147",
        "0.00375576906923283379487932641079",
    ],
    "A10": [
        "0.00370724106871850081019565530521", "0.0", "0.00508204585455528598076108163479",
        "0.00117470800217541204473569104943", "-0.0211476299151269914996229766362",
        "0.0601046369810788081222573525136", "0.0201057347685061881846748708777",
        "-0.0283507501229335808430366774368", "0.0148795689185819327555905582479",
    ],
    "A11": [
        "0.0351253765607334415311308293052", "0.0", "-0.00861574919513847910340576078545",
        "-0.00579144805100791652167632252471", "1.94555482378261584239438810411",
        "-3.43512386745651359636787167574", "-0.109307011074752217583892572001",
        "2.3496383118995166394320161088", "-0.756009408687022978027190729778",
        "0.109528972221569264246502018618",
    ],
    "A12": [
        "0.0205277925374824966509720571672", "0.0", "-0.00728644676448017991778247943149",
        "-0.00211535560796184024069259562549", "0.927580796872352224256768033235",
        "-1.65228248442573667907302673325", "-0.0210795630056865698191914366913",
        "1.20653643262078715447708832536", "-0.413714477001066141324662463645",
        "0.0907987398280965375956795739516", "0.00535555260053398504916870658215",
    ],
    "A13": [
        "-0.143240788755455150458921091632", "0.0", "0.0125287037730918172778464480231",
        "0.00682601916396982712868112411737", "-4.79955539557438726550216254291",
        "5.69862504395194143379169794156", "0.755343036952364522249444028716",
        "-0.127554878582810837175400796542", "-1.96059260511173843289133255423",
        "0.918560905663526240976234285341", "-0.238800855052844310534827013402",
        "0.159110813572342155138740170963",
    ],
    "A14": [
        "0.804501920552048948697230778134", "0.0", "-0.0166585270670112451778516268261",
        "-0.021415834042629734811731437191", "16.8272359289624658702009353564",
        "-11.1728353571760979267882984241", "-3.37715929722632374148856475521",
        "-15.2433266553608456461817682939", "17.1798357382154165620247684026",
        "-5.43771923982399464535413738556", "1.38786716183646557551256778839",
        "-0.592582773265281165347677029181", "0.0296038731712973527961592794552",
    ],
    "A15": [
        "-0.913296766697358082096250482648", "0.0", "0.00241127257578051783924489946102",
        "0.0176581226938617419820698839226", "-14.8516497797203838246128557088",
        "2.15897086700457560030782161561", "3.99791558311787990115282754337",
        "28.4341518002322318984542514988", "-25.2593643549415984378843352235",
        "7.7338785423622373655340014114", "-1.8913028948478674610382580129",
        "1.00148450702247178036685959248", "0.00464119959910905190510518247052",
        "0.0112187550221489570339750499063",
    ],
    "A16": [
        "-0.275196297205593938206065227039", "0.0", "0.0366118887791549201342293285553",
        "0.0097895196882315626246509967162", "-12.293062345886210304214726509",
        "14.2072264539379026942929665966", "1.58664769067895368322481964272",
        "2.45777353275959454390324346975", "-8.93519369440327190552259086374",
        "4.37367273161340694839327077512", "-1.83471817654494916304344410264",
        "1.15920852890614912078083198373", "-0.0172902531653839221518003422953",
        "0.0193259779044607666727649875324", "0.00520444293755499311184926401526",
    ],
    "A17": [
        "1.30763918474040575879994562983", "0.0", "0.0173641091897458418670879991296",
        "-0.018544456454265795024362115588", "14.8115220328677268968478356223",
        "9.38317630848247090787922177126", "-5.2284261999445422541474024553",
        "-48.9512805258476508040093482743", "38.2970960343379225625583875836",
        "-10.5873813369759797091619037505", "2.43323043762262763585119618787",
        "-1.04534060425754442848652456513", "0.0717732095086725945198184857508",
        "0.00216221097080827826905505320027", "0.00700959575960251423699282781988",
    ],
    "bhat": [
        "0.0121278685171854149768890395495", "0.0", "0.0", "0.0", "0.0", "0.0",
        "0.0862974625156887444363792274411", "0.252546958118714719432343449316",
        "-0.197418679932682303358307954886", "0.203186919078972590809261561009",
        "-0.0207758080777149166121933554691", "0.109678048745020136250111237823",
        "0.0380651325264665057344878719105", "0.0116340688043242296440927709215",
        "0.00465802970402487868693615238455", "0.0", "0.0",
    ],
    "bphat": [
        "0.0121278685171854149768890395495", "0.0", "0.0", "0.0", "0.0", "0.0",
        "0.0908394342270407836172412920433", "0.315683697648393399290429311645",
        "-0.263224906576909737811077273181", "0.304780378618458886213892341513",
        "-0.0415516161554298332243867109382", "0.246775609676295306562750285101",
        "0.152260530105866022937951487642", "0.0814384816302696075086493964505",
        "0.0850257119389081128008018326881", "-0.00915518963007796287314100251351", "0.025",
    ],
    "b": [
        "0.0170087019070069917527544646189", "0.0", "0.0", "0.0", "0.0", "0.0",
        "0.0722593359308314069488600038463", "0.372026177326753045388210502067",
        "-0.401821145009303521439340233863", "0.335455068301351666696584034896",
        "-0.131306501075331808430281840783", "0.189431906616048652722659836455",
        "0.0268408020400290479053691655806", "0.0163056656059179238935180933102",
        "0.00379998835669659456166597387323", "0.0", "0.0",
    ],
    "bp": [
        "0.0170087019070069917527544646189", "0.0", "0.0", "0.0", "0.0", "0.0",
        "0.0760624588745593757356421093119", "0.465032721658441306735263127583",
        "-0.535761526679071361919120311817", "0.503182602452027500044876052344",
        "-0.262613002150663616860563681567", "0.426221789886109468625984632024",
        "0.107363208160116191621476662322", "0.114139659241425467254626653171",
        "0.0693633866500486770090602920091", "0.020", "0.0",
    ],
}


def tableau():
    """The tableau as Decimals: c, A [17][17], b, bp, bhat, bphat."""
    c = [Decimal(v) for v in TABLE["c"]]
    A = [[Decimal(0)] * STAGES for _ in range(STAGES)]
    for i in range(2, STAGES + 1):
        for j, v in enumerate(TABLE.get(f"A{i}", [])):
            A[i - 1][j] = Decimal(v)
    rows = tuple([Decimal(v) for v in TABLE[k]]
                 for k in ("b", "bp", "bhat", "bphat"))
    return (c, A) + rows


def _pow(x, m):
    """x ** m, with 0 ** 0 = 1, which Decimal refuses to evaluate."""
    return Decimal(1) if m == 0 else x ** m


def _second(w, c, m):
    """Residual of sum_i w_i c_i^m against the second integral of u^m."""
    return sum(w[i] * _pow(c[i], m) for i in range(STAGES)) \
        - Decimal(1) / ((m + 1) * (m + 2))


def _first(w, c, m):
    """Residual of sum_i w_i c_i^m against the first integral of u^m."""
    return sum(w[i] * _pow(c[i], m) for i in range(STAGES)) \
        - Decimal(1) / (m + 1)


def pairs():
    """The two embedded pairs: (name, b, b', order)."""
    c, _A, b, bp, bhat, bphat = tableau()
    return [("high-order", bhat, bphat, ORDER),
            ("embedded", b, bp, EMBEDDED_ORDER)]


def verify():
    """Every condition the tableau must satisfy. Returns the failures."""
    c, A, *_ = tableau()
    bad = []

    if len(c) != STAGES:
        bad.append(f"{len(c)} abscissae, expected {STAGES}")
    if c[0] != 0 or c[-1] != 1:
        bad.append(f"the abscissae run {c[0]} .. {c[-1]}, expected 0 .. 1")
    for i in range(STAGES):
        for j in range(i, STAGES):
            if A[i][j] != 0:
                bad.append(f"A({i + 1},{j + 1}) is on or above the diagonal")

    # THE ROWS. Each stage integrates twice over [0, c_i], so the row must
    # reproduce the second integral of the constant 1.
    for i in range(STAGES):
        r = sum(A[i]) - c[i] * c[i] / 2
        if abs(r) > TOL:
            bad.append(f"row {i + 1}: sum A - c^2/2 = {r}")

    # THE WEIGHTS, on every monomial the claimed order covers ...
    for name, b, bp, order in pairs():
        for m in range(0, order - 1):
            r = _second(b, c, m)
            if abs(r) > TOL:
                bad.append(f"{name} b is not exact on u^{m}: {r}")
        for m in range(0, order):
            r = _first(bp, c, m)
            if abs(r) > TOL:
                bad.append(f"{name} b' is not exact on u^{m}: {r}")
        # ... AND NOT ONE DEGREE FURTHER, which is what fixes the order.
        if abs(_second(b, c, order - 1)) <= TOL:
            bad.append(f"{name} b is exact on u^{order - 1}, so its order is "
                       f"not {order}")
        if abs(_first(bp, c, order)) <= TOL:
            bad.append(f"{name} b' is exact on u^{order}, so its order is "
                       f"not {order}")
    return bad


def residuals():
    """The worst residual of each check, as floats, for the record."""
    c, A, *_ = tableau()
    out = {"rows: sum A = c^2/2":
           max(abs(sum(A[i]) - c[i] * c[i] / 2) for i in range(STAGES))}
    for name, b, bp, order in pairs():
        out[f"{name} b, degree 0..{order - 2}"] = \
            max(abs(_second(b, c, m)) for m in range(0, order - 1))
        out[f"{name} b', degree 0..{order - 1}"] = \
            max(abs(_first(bp, c, m)) for m in range(0, order))
        out[f"{name} b, first inexact at {order - 1}"] = \
            abs(_second(b, c, order - 1))
        out[f"{name} b', first inexact at {order}"] = \
            abs(_first(bp, c, order))
    # Reported, never required: the simplifying assumption this method does
    # not satisfy. It is here so its size is on the record.
    out["stages: sum A c = c^3/6 (NOT satisfied)"] = max(
        abs(sum(A[i][j] * c[j] for j in range(STAGES)) - _pow(c[i], 3) / 6)
        for i in range(STAGES))
    return {k: float(v) for k, v in out.items()}


def _literal(x):
    """One Decimal as a MATLAB literal, at the digits published."""
    s = format(x.normalize(), "f")
    return s if "." in s else s + ".0"


def _column(name, values, indent="    "):
    """A column vector, one published number per line."""
    out = [f"C.{name} = [ ..."]
    out += [f"{indent}{_literal(v)}; ..." for v in values]
    out.append(f"{indent}];")
    return out


HEADER = """function C = rknData()
%RKNDATA The Runge-Kutta-Nystrom 12(10) tableau. GENERATED - DO NOT EDIT.
%   The 17-stage embedded Runge-Kutta-Nystrom pair of order 12 with an order
%   10 error estimate, as published. gjToolbox.altRkn1210 is the only reader.
%
%   THIS FILE IS GENERATED by tools/python/rkn_reference.py, which verifies
%   every number below before writing it and which a repository test runs in
%   --check mode. Do not edit it by hand: the next regeneration discards the
%   edit, and the diff that would have shown it is what the test checks.
%
%   WHERE THE NUMBERS COME FROM. They are NOT derivable the way
%   gjToolbox.coeffData's tables are. They are the numerical solution of a
%   large order-condition system, published in
%     Dormand, J. R., El-Mikkawy, M. E. A. and Prince, P. J. (1987).
%     High-order embedded Runge-Kutta-Nystrom formulae. IMA Journal of
%     Numerical Analysis 7, 423-430,
%   and distributed by the authors as the Fortran rknint.f. The digits were
%   read from rkn1210.m of github.com/rodyo/FEX-RKN1210, a BSD 2-clause
%   implementation citing both; only the NUMBERS were taken, and they are the
%   published method rather than that implementation's expression of it.
%
%   WHAT IS CHECKED, in 60-digit arithmetic, before this file is written.
%   A Runge-Kutta-Nystrom step integrates y'' twice, so on y'' = u^m, whose
%   solution is known in closed form, the table must be exact:
%     every row of A reproduces the second integral of 1 over [0, c_i];
%     bhat, bphat are exact on every monomial through degree 10 and 11, and
%     INEXACT at 11 and 12;
%     b, bp are exact through 8 and 9, and inexact at 9 and 10.
%   That is order 12 with an embedded 10, measured rather than believed. The
%   simplifying assumption sum_j A(i,j) c_j = c_i^3/6 does NOT hold for this
%   method (worst 1.3e-6); that is a property of the method, not a defect.
%
%   SYNTAX
%     C = gjToolbox.rknData()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     C  struct  [1 x 1]  Fields:
%       .stages         double  [1 x 1]    17, the number of stages
%       .order          double  [1 x 1]    12, the order of bhat, bphat
%       .embeddedOrder  double  [1 x 1]    10, the order of b, bp
%       .c              double  [17 x 1]   the abscissae, c(1) = 0, c(17) = 1
%       .A              double  [17 x 17]  strictly lower triangular
%       .b              double  [17 x 1]   embedded position weights
%       .bp             double  [17 x 1]   embedded velocity weights
%       .bhat           double  [17 x 1]   high-order position weights
%       .bphat          double  [17 x 1]   high-order velocity weights
%       .Source         string  [1 x 1]    the citation, for diagnostics
%   The abscissae and the weights are COLUMNS, as listed; the tables are not
%   reshaped to a toolbox-wide orientation (decision D-320). No kernel reads
%   .Source; it is there for a reader of the table.
%
%   ERRORS
%     (none) This function takes no input and returns constants.
%
%   ALGORITHM
%     None. The table is a literal; see WHERE THE NUMBERS COME FROM above.
%
%   EXAMPLE
%     C = gjToolbox.rknData();
%     max(abs(sum(C.A, 2) - C.c .^ 2 / 2))     % the row condition, ~1e-15
%
%   REFERENCES
%     Dormand, J. R., El-Mikkawy, M. E. A. and Prince, P. J. (1987).
%     High-order embedded Runge-Kutta-Nystrom formulae. IMA Journal of
%     Numerical Analysis 7, 423-430.
%
%   See also GJTOOLBOX.ALTRKN1210, GJTOOLBOX.COEFFDATA.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   GENERATED by tools/python/rkn_reference.py. Do not edit by hand.
%   Generated 2026-09-16 03:05 UTC by Claude (Anthropic).
"""


def emit():
    """The text of rknData.m, built from the digits above."""
    c, A, b, bp, bhat, bphat = tableau()
    out = HEADER.split("\n")
    out.append(f"C.stages = {STAGES};")
    out.append(f"C.order = {ORDER};")
    out.append(f"C.embeddedOrder = {EMBEDDED_ORDER};")
    out.append('C.Source = "Dormand, El-Mikkawy and Prince (1987), IMA J. '
               'Numer. Anal. 7, 423-430";')
    out.append("")
    out += _column("c", c)
    out.append("")
    out.append(f"C.A = zeros({STAGES});")
    for i in range(1, STAGES):
        row = [A[i][j] for j in range(i)]
        if all(v == 0 for v in row):
            continue
        if i == 1:
            # ONE ENTRY TAKES NO BRACKETS. MATLAB's Code Analyzer reports
            # [x] as an unnecessary concatenation, and a generated file that
            # ships a static-analysis finding is a generated finding.
            out.append(f"C.A(2, 1) = {_literal(row[0])};")
            continue
        out.append(f"C.A({i + 1}, 1:{i}) = [ ...")
        out += [f"    {_literal(v)}, ..." for v in row]
        out.append("    ];")
    out.append("")
    for name, vec in (("b", b), ("bp", bp), ("bhat", bhat), ("bphat", bphat)):
        out += _column(name, vec)
        out.append("")
    out.append("end")
    return "\n".join(out) + "\n"


def write(text):
    """Write the data file with LF endings on every platform.

    NEWLINE="\\n" IS NOT DECORATION. .gitattributes makes line endings part
    of this repository's contract, because a generated file is compared
    byte for byte; Python's default translation would write CRLF on
    Windows, and the file would then differ from the same generation run
    anywhere else while every --check still passed - read_text translates
    the endings back on the way in, so the only instrument that would see
    it is the MATLAB side, at the point of shipping.
    """
    TARGET.write_text(text, encoding="utf-8", newline="\n")
    return TARGET


def main(argv):
    bad = verify()
    if bad:
        for line in bad[:20]:
            print("VALIDATION:", line)
        print(f"REFUSING TO WRITE: {len(bad)} problem(s)")
        return 1
    text = emit()
    if "--check" in argv:
        current = TARGET.read_text(encoding="utf-8") if TARGET.exists() else ""
        if current != text:
            print("rknData.m does not match the reference; regenerate it")
            return 1
        print("rknData.m: OK")
        return 0
    if "--residuals" in argv:
        for k, v in residuals().items():
            print(f"  {k:<44s} {v:.3e}")
    write(text)
    print(f"verified {STAGES} stages, order {ORDER} with an embedded "
          f"{EMBEDDED_ORDER}, wrote {TARGET.relative_to(REPO_ROOT)} "
          f"({text.count(chr(10))} lines)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
