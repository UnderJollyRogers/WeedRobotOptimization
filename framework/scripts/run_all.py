"""Run every table/figure script in dependency order.  Usage: python scripts/run_all.py [--quick] [--no-joint-range]"""
import subprocess, sys, os, time
here = os.path.dirname(os.path.abspath(__file__)); flags = sys.argv[1:]
order = ['fig5_meridian_map.py', 'table3_designs.py', 'table2_verification.py', 'fig4_atlas_profiles.py', 'fig6_lti_sections.py',
         'fig7_load_model.py', 'fig8_design_maps.py', 'fig9_tradeoff.py', 'fig10_positioning.py']
for s in order:
    t = time.time(); print('==>', s, flush=True)
    subprocess.run([sys.executable, os.path.join(here, s)] + flags, check=True)
    print('    done in %.0f s' % (time.time() - t), flush=True)
