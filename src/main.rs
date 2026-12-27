use statrs::distribution::{ContinuousCDF, Normal};

pub struct Inputs{
    pub s: f64,
    pub k: f64,
    pub sigma: f64,
    pub r: f64,
    pub t: f64
}

fn pricer(i: &Inputs) -> (f64, f64){
    let n: Normal = Normal::standard();


    let d1: f64 = ((i.s / i.k).ln()+ ((i.r + i.sigma* i.sigma/2.0)* i.t))/(i.sigma*i.t.sqrt());
    let d2: f64 = d1 - i.sigma*i.t.sqrt();
    let d1_prob: f64 = n.cdf(d1);
    let d2_prob: f64 = n.cdf(d2);
    let d1_prob_neg: f64 = n.cdf(-d1);
    let d2_prob_neg: f64 = n.cdf(-d2);
    let c: f64 = i.s*d1_prob - i.k * (-i.r * i.t).exp() * d2_prob;
    let p: f64 = i.k * (-i.r * i.t).exp() * d2_prob_neg - i.s*d1_prob_neg;

    (c, p)



}


fn main() {
    // implement BSM pricer: created the struct, now pass arguments into pricer func and 
    // calculate with formulas  
    // C = S × N(d₁) − K × e^(−rT) × N(d₂)
    // d₁ = [ln(S/K) + (r + σ²/2) × T] / (σ√T)
    // d₂ = d₁ − σ√T
    // P = K × e^(−rT) × N(−d₂) − S × N(−d₁)

    let call: Inputs = Inputs{
        s: 150.0,
        k: 100.0,
        sigma: 0.2,
        r: 0.05,
        t: 0.1
    };

    let (c, p) = pricer(&call);
    println!("call price: {c}, put price: {p}");
}


#[cfg(test)]
mod test{
    use super::*;

    fn check(s: f64, k: f64, r: f64, sigma: f64, t: f64, call: f64, put: f64) {
    let (c, p) = pricer(&Inputs { s, k, sigma, r, t });
    assert!((c - call).abs() < 1e-4, "call: got {c}, expected {call}");
    assert!((p - put).abs() < 1e-4, "put: got {p}, expected {put}");
}

    #[test]
    fn matches_known_prices() {
        check(100.0, 100.0, 0.05, 0.2, 1.0, 10.4506, 5.5735);
        check(110.0, 100.0, 0.05, 0.2, 1.0, 17.6630, 2.7859);
        check(105.0, 100.0, 0.04, 0.2, 0.25, 7.7477, 1.7527);
        check(80.0, 100.0, 0.05, 0.2, 0.25, 0.0564, 18.8142);
    }
}


