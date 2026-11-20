# Protein FASTA delivery

Enable this module when a run needs the protein FASTA as a declared result. Supply the existing project protein input or let the existing catalog gene rule produce it.

The product receipt binds the delivered FASTA to its SHA-256. Consumers can select the declared `proteins@1` product and verify the file before reading it.
