# Population reference for second differences

For an i.i.d. sequence \(X_t\) of finite, strictly positive variance \(\sigma^2\), set

\[
Y_t=X_{t+2}-2X_{t+1}+X_t.
\]

Independence implies \(\mathrm{Var}(Y_t)=6\sigma^2\). Adjacent differences share two terms with coefficient products \(-2\) and \(-2\), so \(\mathrm{Cov}(Y_t,Y_{t+1})=-4\sigma^2\).

Thus the population lag-one autocorrelation is \(-2/3\) and the population reference for \(\delta=\rho_1(Y)+2/3\) is zero. This is a property of the reference process, not evidence for a new universal physical law.

For a finite sample of \(m\) second differences, the default implementation uses
\[
\widehat\rho_1=\frac{m}{m-1}\frac{\sum_{t=1}^{m-1}(Y_t-\bar Y)(Y_{t+1}-\bar Y)}{\sum_{t=1}^{m}(Y_t-\bar Y)^2}.
\]
The lag-denominator adjustment does not guarantee an unbiased ratio and the result need not be in the Pearson-correlation range. Constant second differences have undefined autocorrelation. A positive or negative deviation is not by itself a significance test. Null-model choice, sample length, stationarity, bootstrap coverage and multiple comparisons require separate justification.

The existing code's significance helper simulates Gaussian i.i.d. samples but computes a normal-approximation two-sided p-value, not an empirical permutation p-value. Its legacy significance flag does not distinguish positive from negative deviations.
