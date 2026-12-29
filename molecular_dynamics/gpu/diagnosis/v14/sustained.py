"""Independent longer timing panel, restricted to the exact-grid candidate."""
from bench14 import measure
from model import FINAL

if __name__=='__main__':
    measure('sustained',FINAL[:2],8,25000,73171)
