//! A fixed set of workers that take numbered jobs from a shared counter. Results are stored by job number,
//! so the output is the same for any number of workers.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

pub fn run<T: Send>(workers: usize, jobs: usize, work: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let workers = workers.clamp(1, jobs.max(1));
    if workers == 1 {
        return (0..jobs).map(work).collect();
    }
    let next = AtomicUsize::new(0);
    let done: Mutex<Vec<Option<T>>> = Mutex::new((0..jobs).map(|_| None).collect());
    std::thread::scope(|scope| {
        for _ in 0..workers {
            scope.spawn(|| loop {
                let job = next.fetch_add(1, Ordering::Relaxed);
                if job >= jobs {
                    return;
                }
                let result = work(job);
                done.lock().unwrap()[job] = Some(result);
            });
        }
    });
    done.into_inner().unwrap().into_iter().map(|x| x.expect("every job ran")).collect()
}

#[cfg(test)]
mod tests {
    #[test]
    fn results_keep_job_order_for_any_number_of_workers() {
        let want: Vec<usize> = (0..300).map(|i| i * i).collect();
        for workers in [1, 4, 12, 500] {
            assert_eq!(super::run(workers, 300, |i| i * i), want);
        }
        assert!(super::run(4, 0, |i| i).is_empty());
    }
}
