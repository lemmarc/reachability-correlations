// Modular reconstruction at a single prime. The driver checks the field parameters.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint32_t;
using Wide = std::uint64_t;
constexpr int N = 90, L = 8192;
using Series = std::array<Word,N+1>;
Word prime;
Word mul(Word x, Word y) { return (Wide(x)*y) % prime; }
Word minus_mod(Word x, Word y) { return x>=y ? x-y : prime+x-y; }
Word power(Word x, Word e) {
    Word y=1;
    for (; e; e>>=1, x=mul(x,x)) if (e&1) y=mul(y,x);
    return y;
}
Word inv(Word x) {
    if (!x) throw std::runtime_error("singular evaluation");
    return power(x,prime-2);
}
// All series use ordinary power coefficients, including inverse factorials.
// At most 91 products of two integers below 2^28 fit in a 64-bit sum.
Word conv(const Series &x, const Series &y, int k) {
    Wide sum=0;
    for(int j=0;j<=k;++j) sum+=Wide(x[j])*y[k-j];
    return sum%prime;
}

using Row = std::array<Word,L>;
void sample(Word z, int index, std::vector<Row> &table, const Series &fact, const Series &ifact) {
    const Word Y=z+1, K=2*z+1, r=inv(Y), free_pair=mul(K,r);
    Series A{},Ap{},App{},D{},F{},S{},M2{};
    std::array<Series,N+1> U{},Ashift{},Up{},Square{};
    std::array<Word,N*N/4+1> rpow;
    rpow[0]=1;
    for(int j=1;j<=N*N/4;j++) rpow[j]=mul(rpow[j-1],r);
    A[0]=1;
    Word yn=1,kn=1,an=1,yi=1,ki=1,ai=1;
    for(int n=1;n<=N;++n) {
        yn=mul(yn,yi); kn=mul(kn,ki); an=mul(an,ai);
        yi=mul(yi,Y); ki=mul(ki,K); ai=mul(ai,free_pair);
        A[n]=mul(an,ifact[n]);                  // (K/Y)^binom(n,2) / n!
        Ap[n-1]=mul(n,A[n]);
        // U[h][i] counts i outsiders all reaching the h-set, with no arc back.
        // The convolution U[h] * A(r^h w) = A gives a triangular recurrence.
        U[n][0]=Ashift[n][0]=1;
        for(int h=1;h<n;++h) {
            int i=n-h;
            Ashift[h][i]=mul(A[i],rpow[h*i]);
            U[h][i]=minus_mod(A[i],conv(U[h],Ashift[h],i));
            Up[h][i-1]=mul(i,U[h][i]);
            if(i>=2) Square[h][i-2]=conv(Up[h],Up[h],i-2);
        }
        D[n-1]=minus_mod(Ap[n-1],conv(D,A,n-1));  // D*A = A'
        Wide inside=0, cross=0, m2=0;
        for(int h=1;h<n;++h) {
            Word term=mul(S[h-1],U[h][n-h]);
            inside+=term;
            if(n-h>=2) cross+=Wide(S[h-1])*conv(Square[h],Ashift[h],n-h-2);
            m2+=Wide(n-h)*(n-h-1)*term;
        }
        S[n-1]=minus_mod(D[n-1],inside%prime);
        if(n<2) continue;
        App[n-2]=mul(n-1,Ap[n-1]);
        F[n-2]=conv(Ap,D,n-2);
        if(n<3) continue;
        const int k=n-3;
        M2[k]=m2%prime;
        // Mark an ordered pair of distinct labels in the allowed regions.
        Word G=minus_mod((cross%prime+conv(App,D,k))%prime,conv(A,M2,k));
        Word f=mul(yn,mul(F[n-2],fact[n-2]));
        Word g=mul(yn,mul(G,fact[k]));
        Word left=mul(kn,g), right=mul(f,f);
        table[2*k][index]=minus_mod(left,right);
        table[2*k+1][index]=minus_mod(mul(4*Y,left),mul(3*K,right));
    }
}

// The samples at z=2 omega^j are the forward transform of 2^k times the coefficients.
void recover(Row &a, const Row &roots, const Row &scale, int degree) {
    for(int j=1,k=0;j<L;++j) {
        int bit=L/2;
        while(k&bit) { k^=bit; bit>>=1; }
        k^=bit;
        if(j<k) std::swap(a[j],a[k]);
    }
    for(int span=2;span<=L;span*=2)
        for(int start=0;start<L;start+=span)
            for(int i=start;i<start+span/2;++i) {
                Word x=a[i],y=mul(a[i+span/2],roots[(i-start)*(L/span)]);
                a[i]=(x+y>=prime ? x+y-prime : x+y);
                a[i+span/2]=minus_mod(x,y);
            }
    for(int k=0;k<=degree;++k) a[k]=mul(a[k],scale[k]);
    for(int k=degree+1;k<L;++k)
        if(a[k]) throw std::runtime_error("degree bound exceeded");
    std::cout.write(reinterpret_cast<const char*>(a.data()),(degree+1)*sizeof(Word));
}

int main(int argc,char **argv) {
    if(argc!=3) return 2;
    prime=std::stoul(argv[1]);
    Word omega=std::stoul(argv[2]);
    if(prime<=L || prime>=1u<<28 || omega>=prime ||
       power(omega,L/2)!=prime-1 || power(2,L)==1) return 2;
    Series fact{1},ifact{1};
    for(int i=1;i<=N;++i) { fact[i]=mul(i,fact[i-1]); ifact[i]=inv(fact[i]); }
    std::vector<Row> table(2*(N-2));
    Row roots,scale;
    Word z=2, w=inv(omega), h=inv(2);
    roots[0]=1; scale[0]=inv(L);
    for(int j=0;j<L;++j) {
        sample(z,j,table,fact,ifact);
        z=mul(z,omega);
        if(j) { roots[j]=mul(roots[j-1],w); scale[j]=mul(scale[j-1],h); }
    }
    for(int n=3;n<=N;++n)
        for(int i=0;i<2;++i) recover(table[2*(n-3)+i],roots,scale,n*(n-1)+i);
    return std::cout.flush() ? 0 : 1;
}
