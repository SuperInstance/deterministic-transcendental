extern crate deterministic_transcendental;
use deterministic_transcendental::interval::*;

fn main() {
    for i in 0..4000 {
        let x = -6.283185307179586 + (i as f64) * 12.566370614359172 / 3999.0;
        let (sl, sh) = sin_interval_q64(x).unwrap();
        let (cl, ch) = cos_interval_q64(x).unwrap();
        println!("sin {:?} {} {}", x, sl, sh);
        println!("cos {:?} {} {}", x, cl, ch);
    }
    for i in 0..2000 {
        let x = -10.0 + (i as f64) * 20.0 / 1999.0;
        if let Some((el, eh)) = exp_interval_q64(x) {
            println!("exp {:?} {} {}", x, el, eh);
        }
    }
    for i in 0..2000 {
        let x = 1e-6 * (1e12f64).powf(i as f64 / 1999.0);
        if let Some((ll, lh)) = ln_interval_q64(x) {
            println!("ln {:?} {} {}", x, ll, lh);
        }
    }
}
