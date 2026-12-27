from bench import run,orders
# During this extra suite the first 1,000 steps can be checked against verify.
# report.py checks every step in the logs against the completed 1 ns trajectories.
run('follow',['combo','ratio','hybrid','joint'],1500,orders(4,8))
