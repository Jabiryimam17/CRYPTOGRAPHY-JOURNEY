#include <bits/stdc++.h>
using namespace std;
long long sr(long long n, set<long long>& dp) {

    if (dp.contains(n)) return 0;
    dp.emplace(n);
    long long m=n/2;
    return sr(m, dp)+sr(m+(n%2?2:-2), dp)+sr(m+1,dp)+sr(m-1, dp);
}
int main() {
    cout << "ECNT initialized!" << '\n';
    long long n;
    cin >> n;
    set<long long> dp;
    for (int b{0}; b < 5; b++) dp.emplace(b);
    sr(n, dp);
    return 0;
}