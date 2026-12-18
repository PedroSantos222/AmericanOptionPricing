#include <iostream>
#include <cmath>
#include <vector>
#include <algorithm>


double EuropeanCallBS(double S0, double K, double r,
                      double q, double sigma, double T) {

    double d1 {
        (std::log(S0/K) + (r-q+0.5*sigma*sigma)*T)
        / (sigma*std::sqrt(T))
    };

    double d2 {d1 - sigma*std::sqrt(T)};

    double N1 {0.5*std::erfc(-d1/std::sqrt(2.0))};
    double N2 {0.5*std::erfc(-d2/std::sqrt(2.0))};

    return S0*std::exp(-q*T)*N1 - K*std::exp(-r*T)*N2;
}


double AmericanCallPrice(double S0, double K, double r, double q, double sigma, double T, int N){
    double delta_t {T/N}; // making the divison of the interval into N pieces 
    double u {std::exp(sigma*std::sqrt(delta_t))};//how the stock moves up
    double d{std::exp(-sigma*std::sqrt(delta_t))};//how the stock moves down
    double p {(std::exp((r-q)*delta_t)-d)/(u-d)}; //probability that the stock goes up


    std::vector<double> optionPrices(N+1); //compute the last vector of the option price
        for(int i{};i<=N;i++){
            double S {S0*std::pow(u,N-i)*std::pow(d,i)};
            double V {std::max(S-K,0.0)};
            optionPrices[i]=V;
        };
    
    //and now we need to do the rest of the binomial tree    
    for(int n{1}; n<=N; n++){
        for(int i{};i<=N-n;i++){
            double S {S0*std::pow(u,N-n-i)*std::pow(d,i)}; //price of the stock at that node
            double Vi1 {std::max(S-K,0.0)}; // what we get if we exercise
            double Vi2 {std::exp(-r*delta_t)*(p*optionPrices[i]+(1-p)*optionPrices[i+1])}; //what we get if we don´t exercise the option
            double Vi {std::max(Vi1,Vi2)};
            optionPrices[i]= Vi;
        };
    };
    return optionPrices[0];
};


int main(){
    
    double S0 {81};
    double K {80};
    double r {0.04};
    double q {0.03};
    double sigma {0.04};
    double T {2};
    int N {20};

    double american {
        AmericanCallPrice(S0,K,r,0,sigma,T,N)
    };

    double european {
        EuropeanCallBS(S0,K,r,0,sigma,T)
    };

    std::cout << "American call (Binomial) without dividends: " << american << '\n';
    std::cout << "European call (Black-Scholes): " << european << '\n';

    std::cout << "Difference: " << american-european << '\n';


    std::cout << "Americal call (Binomial) now assuming dividends: " << AmericanCallPrice(S0,K,r,q,sigma,T,N);

    return 0;
};