"""Run the analytical checks from the project root."""
if __name__ == '__main__':
    from runpy import run_module
    run_module('analysis.theory', run_name='__main__')
