import java.io.*;
import java.math.BigInteger;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;

public class ReconstructSecret {
    static class P { BigInteger x,y; int idx; P(BigInteger x, BigInteger y, int idx){ this.x=x; this.y=y; this.idx=idx; } }

    public static void main(String[] args) throws Exception {
        if(args.length==0){ System.err.println("Usage: java ReconstructSecret <input.json>"); return; }
        String s = new String(Files.readAllBytes(Paths.get(args[0])), "UTF-8");

        // extract numeric keyed entries: "123": { "base": "b", "value": "v" }
        Pattern p = Pattern.compile("\"(\\d+)\"\\s*:\\s*\\{[^}]*?\"base\"\\s*:\\s*\"(\\d+)\"\\s*,\\s*\"value\"\\s*:\\s*\"([0-9a-zA-Z]+)\"[^}]*?\\}", Pattern.CASE_INSENSITIVE|Pattern.DOTALL);
        Matcher m = p.matcher(s);
        List<P> pts = new ArrayList<>();
        while(m.find()){
            int idx = Integer.parseInt(m.group(1));
            int base = Integer.parseInt(m.group(2));
            String val = m.group(3).toLowerCase();
            BigInteger y = new BigInteger(val, base);
            BigInteger x = BigInteger.valueOf(idx);
            pts.add(new P(x,y,idx));
        }
        if(pts.isEmpty()){ System.err.println("No numeric shares found in JSON"); return; }

        // extract keys.n and keys.k if present
        Pattern keysP = Pattern.compile("\"keys\"\\s*:\\s*\\{[^}]*?\"n\"\\s*:\\s*(\\d+)[^}]*?\"k\"\\s*:\\s*(\\d+)[^}]*?\\}", Pattern.CASE_INSENSITIVE|Pattern.DOTALL);
        Matcher mk = keysP.matcher(s);
        int n = pts.size(), k = -1;
        if(mk.find()){
            try{ n = Integer.parseInt(mk.group(1)); k = Integer.parseInt(mk.group(2)); } catch(Exception e){}
        }
        if(k==-1){
            // if k absent, assume minimal k = degree+1 unknown. We'll require user to pass k or use all points.
            // Fallback: use all points (interpolation degree = n-1)
            k = pts.size();
        }

        // sort by idx for deterministic combos
        pts.sort(Comparator.comparing(p2->p2.idx));

        int N = pts.size();
        int need = k;
        if(need > N){ System.err.println("k > number of provided shares"); return; }

        // generate combinations of indices [0..N-1] choose need
        List<int[]> combos = new ArrayList<>();
        genCombos(N, need, 0, new int[need], 0, combos);

        BigInteger bestSecret = null;
        int bestMatches = -1;
        int[] bestCombo = null;
        List<Integer> bestWrong = null;

        for(int[] combo : combos){
            // prepare arrays of chosen points
            P[] sel = new P[need];
            for(int i=0;i<need;i++) sel[i]=pts.get(combo[i]);

            // compute candidate secret = f(0)
            BigInteger cand = computeFAt(BigInteger.ZERO, sel);
            if(cand==null) continue; // not exact integer -> skip

            // for all points, evaluate f(x) using same sel basis; count matches
            List<Integer> wrongIds = new ArrayList<>();
            int matches = 0;
            for(P q : pts){
                BigInteger val = computeFAt(q.x, sel);
                if(val!=null && val.equals(q.y)) matches++;
                else wrongIds.add(q.idx);
            }

            if(matches > bestMatches){
                bestMatches = matches;
                bestSecret = cand;
                bestCombo = combo.clone();
                bestWrong = wrongIds;
            }
        }

        if(bestSecret==null){
            System.out.println("Failed to reconstruct a consistent secret from any combination of k shares.");
        } else {
            System.out.println("Recovered secret (decimal):");
            System.out.println(bestSecret.toString());
            System.out.println();
            System.out.println("Using share indices (x values) from combination:");
            for(int i:bestCombo) System.out.print(pts.get(i).idx + " ");
            System.out.println();
            System.out.println("Number of matching shares: " + bestMatches + " / " + N);
            if(bestWrong==null || bestWrong.isEmpty()){
                System.out.println("No wrong shares detected.");
            } else {
                System.out.println("Shares that appear wrong (their x indices): " + bestWrong);
            }
        }
    }

    // generate combinations (n choose k)
    static void genCombos(int n, int k, int start, int[] cur, int depth, List<int[]> out){
        if(depth==k){ out.add(cur.clone()); return; }
        for(int i=start;i<=n-(k-depth);i++){
            cur[depth]=i;
            genCombos(n,k,i+1,cur,depth+1,out);
        }
    }

    // compute f(x) for polynomial defined by points sel[] using Lagrange basis.
    // Returns BigInteger value if exact integer; otherwise null.
    static BigInteger computeFAt(BigInteger x, P[] sel){
        int m = sel.length;
        // We'll compute rational sum as N/D
        BigInteger N = BigInteger.ZERO;
        BigInteger D = BigInteger.ONE;

        for(int i=0;i<m;i++){
            BigInteger num = sel[i].y; // y_i
            BigInteger den = BigInteger.ONE;
            for(int j=0;j<m;j++){
                if(i==j) continue;
                // multiply numerator by (x - x_j)
                BigInteger termNumFactor = x.subtract(sel[j].x);
                num = num.multiply(termNumFactor);
                // multiply denominator by (x_i - x_j)
                BigInteger termDenFactor = sel[i].x.subtract(sel[j].x);
                den = den.multiply(termDenFactor);
            }
            // Now term = num / den
            // Add to running sum: N/D + num/den = (N*den + num*D) / (D*den)
            BigInteger newN = N.multiply(den).add(num.multiply(D));
            BigInteger newD = D.multiply(den);
            // reduce a bit to keep sizes reasonable (optional)
            BigInteger g = newN.gcd(newD);
            if(!g.equals(BigInteger.ONE)){
                newN = newN.divide(g);
                newD = newD.divide(g);
            }
            N = newN;
            D = newD;
        }
        // final rational N/D should be integer if points correspond to polynomial with integer coefficients
        if(D.signum()==0) return null;
        // exact division?
        BigInteger[] qr = N.divideAndRemainder(D);
        if(!qr[1].equals(BigInteger.ZERO)) return null;
        return qr[0];
    }
}
