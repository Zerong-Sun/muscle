"""Extra seed triples, started after the independent timing panels."""
from concurrent.futures import ThreadPoolExecutor
from longrun import jobs, simulate
from model import FINAL


if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(simulate,[job for job in jobs(FINAL) if job[1]>505]))
