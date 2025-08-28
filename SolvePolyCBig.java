// Save as SolvePolyCBig.java
import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.*;
import org.json.*;

public class SolvePolyCBig {

    // Rational number with BigInteger numerator and denominator (always reduced)
    static class Rational {
        BigInteger num;
        BigInteger den;

        public Rational(BigInteger n, BigInteger d) {
            if (d.signum() == 0) throw new ArithmeticException("Denominator zero");
            // normalize sign
            if (d.signum() < 0) {
                n = n.negate();
                d = d.negate();
            }
            BigInteger g = n.gcd(d);
            if (!g.equals(BigInteger.ONE)) {
                n = n.divide(g);
                d = d.divide(g);
            }
            this.num = n;
            this.den = d;
        }

        public Rational(long v) { this(BigInteger.valueOf(v), BigInteger.ONE); }
        public Rational(BigInteger v) { this(v, BigInteger.ONE); }

        public static Rational zero() { return new Rational(BigInteger.ZERO, BigInteger.ONE); }
        public static Rational one() { return new Rational(BigInteger.ONE, BigInteger.ONE); }

        public Rational add(Rational o) {
            BigInteger n = this.num.multiply(o.den).add(o.num.multiply(this.den));
            BigInteger d = this.den.multiply(o.den);
            return new Rational(n, d);
        }
        public Rational sub(Rational o) {
            BigInteger n = this.num.multiply(o.den).subtract(o.num.multiply(this.den));
            BigInteger d = this.den.multiply(o.den);
            return new Rational(n, d);
        }
        public Rational mul(Rational o) {
            return new Rational(this.num.multiply(o.num), this.den.multiply(o.den));
        }
        public Rational div(Rational o) {
            if (o.num.equals(BigInteger.ZERO)) throw new ArithmeticException("Divide by zero");
            return new Rational(this.num.multiply(o.den), this.den.multiply(o.num));
        }
        public boolean isZero() { return this.num.equals(BigInteger.ZERO); }

        @Override
        public String toString() {
            if (den.equals(BigInteger.ONE)) return num.toString();
            return num.toString() + "/" + den.toString();
        }
    }

    // decode y (big) from given base
    static BigInteger decodeValue(String valueStr, int base) {
        try {
            return new BigInteger(valueStr.trim(), base);
        } catch (Exception e) {
            throw new IllegalArgumentException("Invalid value '" + valueStr + "' for base " + base);
        }
    }

    // Build Vandermonde matrix
    static Rational[][] buildVandermonde(long[] xs, int m) {
        int n = xs.length;
        Rational[][] A = new Rational[n][m + 1];
        for (int i = 0; i < n; i++) {
            BigInteger xi = BigInteger.valueOf(xs[i]);
            for (int j = 0; j <= m; j++) {
                int power = m - j;
                BigInteger val = xi.pow(power);
                A[i][j] = new Rational(val);
            }
        }
        return A;
    }

    // Gaussian elimination with rationals
    static Rational[] solveGauss(Rational[][] A, Rational[] b) {
        int n = b.length;
        Rational[][] M = new Rational[n][n + 1];
        for (int i = 0; i < n; i++) {
            System.arraycopy(A[i], 0, M[i], 0, n);
            M[i][n] = b[i];
        }

        for (int col = 0; col < n; col++) {
            int pivot = -1;
            for (int r = col; r < n; r++) {
                if (!M[r][col].isZero()) { pivot = r; break; }
            }
            if (pivot == -1) throw new ArithmeticException("Singular matrix (duplicate x values?)");

            if (pivot != col) {
                Rational[] tmp = M[col];
                M[col] = M[pivot];
                M[pivot] = tmp;
            }

            for (int r = col + 1; r < n; r++) {
                if (M[r][col].isZero()) continue;
                Rational factor = M[r][col].div(M[col][col]);
                for (int c = col; c <= n; c++) {
                    M[r][c] = M[r][c].sub(factor.mul(M[col][c]));
                }
            }
        }

        Rational[] x = new Rational[n];
        for (int i = n - 1; i >= 0; i--) {
            Rational sum = M[i][n];
            for (int j = i + 1; j < n; j++) sum = sum.sub(M[i][j].mul(x[j]));
            x[i] = sum.div(M[i][i]);
        }
        return x;
    }

    public static void main(String[] args) throws IOException {
        String fileName = args.length > 0 ? args[0] : "test1.json";
        String content = new String(Files.readAllBytes(Paths.get(fileName)));
        JSONObject json = new JSONObject(content);

        if (!json.has("keys")) {
            System.out.println("JSON must contain 'keys' with n and k");
            return;
        }
        JSONObject keys = json.getJSONObject("keys");
        int nDeclared = keys.getInt("n");
        int k = keys.getInt("k");
        if (k <= 0) {
            System.out.println("Invalid k in keys");
            return;
        }
        int m = k - 1;

        List<Long> xList = new ArrayList<>();
        List<BigInteger> yList = new ArrayList<>();

        for (String key : json.keySet()) {
            if (key.equals("keys")) continue;
            long x = Long.parseLong(key);
            JSONObject obj = json.getJSONObject(key);
            int base = obj.getInt("base");
            String valueStr = obj.getString("value");
            BigInteger y = decodeValue(valueStr, base);
            xList.add(x);
            yList.add(y);
        }

        if (xList.size() < k) {
            System.out.println("Not enough roots provided: have " + xList.size() + ", need " + k);
            return;
        }

        List<Integer> order = new ArrayList<>();
        for (int i = 0; i < xList.size(); i++) order.add(i);
        order.sort(Comparator.comparingLong(i -> xList.get(i)));

        List<Long> xsChosen = new ArrayList<>();
        List<BigInteger> ysChosen = new ArrayList<>();
        Set<Long> seenX = new HashSet<>();
        for (int idx : order) {
            long xv = xList.get(idx);
            if (seenX.contains(xv)) continue;
            xsChosen.add(xv);
            ysChosen.add(yList.get(idx));
            seenX.add(xv);
            if (xsChosen.size() == k) break;
        }
        if (xsChosen.size() < k) {
            System.out.println("Not enough unique x-values to pick k roots.");
            return;
        }

        long[] xs = new long[k];
        Rational[] bs = new Rational[k];
        for (int i = 0; i < k; i++) {
            xs[i] = xsChosen.get(i);
            bs[i] = new Rational(ysChosen.get(i));
        }

        Rational[][] A = buildVandermonde(xs, m);

        Rational[] coeffs;
        try {
            coeffs = solveGauss(A, bs);
        } catch (ArithmeticException ex) {
            System.out.println("Solve error: " + ex.getMessage());
            return;
        }

        System.out.println("Used k=" + k + " roots (degree m=" + m + ").");
        System.out.println("Chosen roots (x -> y):");
        for (int i = 0; i < k; i++) {
            System.out.println("  " + xs[i] + " -> " + ysChosen.get(i));
        }

        System.out.println("\nPolynomial coefficients (highest-degree -> constant):");
        for (int i = 0; i < coeffs.length; i++) {
            System.out.println("  a_" + (m - i) + " = " + coeffs[i].toString());
        }

        System.out.println("\nConstant term c = " + coeffs[coeffs.length - 1].toString());
    }
}
