#include <Rcpp.h>
#include <map>
#include <algorithm>
#include <numeric>
using namespace Rcpp;

// Twice the centered midrank is integer, including for ties.
static std::vector<int> rank_pattern(NumericMatrix x, int col) {
    std::vector<int> pattern;
    for (int i = 0; i < x.nrow(); i++)
        pattern.push_back(std::lround(2*x(i,col) - x.nrow()-1));
    std::sort(pattern.begin(), pattern.end());
    return pattern;
}

// Enumerate each distinct assignment of the bacterial ranks. All arrangements
// have the same multiplicity. Cache tails by the two marginal tie patterns.
// [[Rcpp::export]]
NumericMatrix exact_tails(NumericMatrix gene, NumericMatrix genus) {
    int n = gene.nrow();
    if (n > 10 || genus.nrow() != n) stop("Invalid permutation dimensions");
    using Pattern = std::vector<int>;
    using Key = std::pair<Pattern, Pattern>;
    std::map<Key, std::vector<double>> cache;
    std::vector<Pattern> genes;
    for (int i=0; i<gene.ncol(); ++i) genes.push_back(rank_pattern(gene,i));
    NumericMatrix result(gene.ncol(),genus.ncol());
    for (int j=0; j<genus.ncol(); ++j) {
        checkUserInterrupt();
        auto sorted = rank_pattern(genus,j);
        for (int i=0; i<gene.ncol(); ++i) {
            auto &tail = cache[{genes[i],sorted}];
            if (tail.empty()) {
                tail.resize(n*n*n+1);
                auto order = sorted;
                do {
                    int dot = std::inner_product(order.begin(),order.end(),genes[i].begin(),0);
                    ++tail[std::abs(dot)];
                } while (std::next_permutation(order.begin(), order.end()));
                for (int k=tail.size()-2;k>=0;--k) tail[k]+=tail[k+1];
            }
            double dot=0;
            for (int k=0;k<n;++k)
                dot += (2*gene(k,i)-n-1)*(2*genus(k,j)-n-1);
            result(i,j)=tail[std::abs(std::lround(dot))]/tail[0];
        }
    }
    return result;
}
