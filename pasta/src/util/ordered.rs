//! Ordered worker results for sequential input and indexed queries.

use std::{
    collections::BTreeMap,
    io,
    num::NonZeroUsize,
    panic::{self, AssertUnwindSafe},
    thread,
};

use crate::util::threads;
use crossbeam_channel::{Receiver, Sender};

/// Bound all unmerged tasks, including results waiting for a slower predecessor.
pub(crate) const IN_FLIGHT_PER_WORKER: usize = 4;

type Outcome<T> = thread::Result<io::Result<T>>;

/// `send` must take a permit before each read and assign consecutive IDs
/// starting at zero. A read error takes the next ID, so earlier tasks and
/// errors are always merged first. Dropping the channels cancels the work.
/// Each worker owns its own `State` across tasks. The state is initialized
/// before the worker starts processing tasks.
pub(crate) fn run<State, Task, T, S, D, M, E>(
    workers: NonZeroUsize,
    send: S,
    decode: D,
    mut merge: M,
) -> Result<(), E>
where
    State: Default + Send,
    Task: Send,
    T: Send,
    S: FnOnce(&Receiver<()>, &Sender<(u64, Task)>) -> Result<(), (u64, io::Error)> + Send,
    D: Fn(&mut State, u64, Task) -> io::Result<T> + Sync,
    M: FnMut(T) -> Result<(), E>,
    E: From<io::Error>,
{
    thread::scope(|scope| {
        // The workers start first, fewer of them when the system cannot start them all.
        let idle = threads::start_idle_scoped(scope, workers)?;
        let in_flight = idle.len() * IN_FLIGHT_PER_WORKER;
        let (work_tx, work_rx) = crossbeam_channel::bounded::<(u64, Task)>(in_flight);
        let (done_tx, done_rx) = crossbeam_channel::bounded::<(u64, Outcome<T>)>(in_flight);

        for t in idle {
            let work_rx = work_rx.clone();
            let done_tx = done_tx.clone();
            let decode = &decode;
            let mut state = State::default();

            t.run(move || {
                for (id, task) in work_rx {
                    // A panic is sent on to be raised on the calling thread in order: a
                    // task that never arrives would leave it waiting forever.
                    let outcome =
                        panic::catch_unwind(AssertUnwindSafe(|| decode(&mut state, id, task)));

                    if done_tx.send((id, outcome)).is_err() {
                        // The caller stopped; it reports why.
                        break;
                    }
                }
            });
        }

        drop(work_rx);

        // One permit per task that may be in flight; this thread returns each once the
        // task is merged. Neither channel can then hold more than `in_flight` tasks.
        let (permits_tx, permits_rx) = crossbeam_channel::bounded(in_flight);

        for _ in 0..in_flight {
            permits_tx
                .send(())
                .expect("the permit channel has room for every permit");
        }

        {
            let done_tx = done_tx.clone();

            // Returning the error drops the work channel, which stops the workers.
            thread::Builder::new()
                .spawn_scoped(scope, move || {
                    // A read error takes the place of the next task, so that it is reported
                    // after every task before it.
                    if let Err((id, e)) = send(&permits_rx, &work_tx) {
                        let _ = done_tx.send((id, Ok(Err(e))));
                    }
                })
                .map_err(threads::failed)?;
        }

        // Only the threads hold this now, so the channel closes when they finish.
        drop(done_tx);

        let mut pending = BTreeMap::new();
        let mut next = 0;

        for (id, outcome) in &done_rx {
            pending.insert(id, outcome);

            while let Some(outcome) = pending.remove(&next) {
                let result = outcome.unwrap_or_else(|payload| panic::resume_unwind(payload));
                merge(result?)?;
                next += 1;

                // The task is merged: let another one in. The reader may have finished.
                let _ = permits_tx.send(());
            }
        }

        Ok(())
    })
}
