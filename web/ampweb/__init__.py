"""ampliconflow web — upload amplicon reads, run the pipeline, get a report.

A small FastAPI application for people who do not use the command line:
a guided form, a job queue that runs the Nextflow pipeline, a private results
page per job, and automatic deletion of all data after a retention period.
"""
__version__ = "0.1.0"
