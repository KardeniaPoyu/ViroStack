"""Resolve the recorded matrix used for acceptance checks."""

from control.config import recorded_abundance


def abundance(self, metric):
    """(policy, path) of the run's own default-policy matrix (its recorded configuration; breadth_filtered
    when it names none, B4-D5), the one its consumers read; ValueError with the reason when there is no
    recorded configuration or viral_abundance is not enabled in it."""
    return recorded_abundance(self.effective, self.run, metric)
