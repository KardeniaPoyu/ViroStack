"""Resolve the recorded matrix used for acceptance checks."""

from control.config import reuses_abundance, run_abundance


def abundance(self, metric):
    """(policy, path) of the run's default-policy matrix (its recorded configuration; breadth_filtered
    when it names none, B4-D5), the one its consumers read: the source run's when this run was made by
    `extend --from-run` with viral_abundance reused. ValueError with the reason when there is no
    recorded configuration or viral_abundance is neither enabled nor reused in it."""
    return run_abundance(self.effective, self.run, metric)


def has_abundance(self):
    """viral_abundance ran in this run or was reused from another one (`extend --from-run`)."""
    return self.enabled("viral_abundance") or reuses_abundance(self.effective)
