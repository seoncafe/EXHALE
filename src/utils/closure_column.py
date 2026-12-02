"""Run or identify a single attenuated closure column under the selected Python ABI."""
from pathlib import Path
import os
import resource
import sys
import tempfile
import time
import traceback
from lower_column import thermal_publication as pub
from lower_column.thermal_fixed_point import FatalEvaluationError, NumericalRefusal, ThermalTimeout


def invoke(operation,root,wind_sha,wind_binary,argv):
    started = time.monotonic()
    import photochem_to_lower_profile as adapter
    args = adapter.parse_adapter_args(argv)
    try:
        inputs = pub.trial_inputs(args,wind_sha,wind_binary)
    except (ValueError, FileNotFoundError) as exc:
        raise FatalEvaluationError(str(exc)) from exc
    fingerprint = pub.digest(inputs)
    if operation == 'identity':
        print('THERMAL_TRIAL '+fingerprint)
        return
    if operation != 'solve':
        raise ValueError('Unknown closure column operation')
    expected = Path(root)
    if expected.name != fingerprint:
        raise FatalEvaluationError('Live physical inputs differ from the requested thermal trial')
    try:
        trial = pub.bind_trial(expected.parent,inputs)
    except ValueError as exc:
        raise FatalEvaluationError(str(exc)) from exc
    target = Path(args.run_dir).resolve(strict=True)
    stage = Path(tempfile.mkdtemp(dir=target,prefix='.thermal-'))
    args.run_dir = str(stage)
    args._thermal_invocation_started = started
    args._thermal_restart_dir = trial
    args._trial_fingerprint = fingerprint
    args._strict_thermal_required = True
    record, solution = adapter.main(args=args)
    try:
        pub.publish_completion(stage,trial,args.profile_name,solution,record)
    except (KeyError, FileNotFoundError, ValueError) as exc:
        raise FatalEvaluationError('Incomplete thermal publication: '+str(exc)) from exc
    work = stage/'photochem_work'
    if work.is_dir():
        # Preserve the adapter's existing public working files at their normal location.
        if (target/work.name).exists():
            raise FatalEvaluationError('Existing photochem_work conflicts with staged publication')
        os.replace(work, target/work.name)
    for name in pub.PRODUCTS.values():
        product = name or args.profile_name
        os.replace(stage/product,target/product)
    os.replace(stage/'thermal_completion.txt',target/'thermal_completion.txt')
    stage.rmdir()
    pub.verify_completion(target,trial,args.profile_name)
    print('published thermal trial '+fingerprint,flush=True)


def main():
    root = "unknown"
    start = time.monotonic()
    status,code,detail='complete',0,'verified'
    try:
        operation,root,wind_sha,wind_bin,*args = sys.argv[1:]
        invoke(operation,root,wind_sha,wind_bin,args)
    except ThermalTimeout as exc:
        status,code,detail='internal_budget',22,str(exc)
    except NumericalRefusal as exc:
        status,code,detail='numerical_unconfirmed',21,str(exc)
    except FatalEvaluationError as exc:
        status,code,detail='physics_or_identity',20,str(exc)
    except SystemExit as exc:
        if str(exc).startswith('REFUSED:'):
            status,code,detail='physics_or_identity',20,str(exc)
        else:
            status,code,detail='execution_failure',23,repr(exc)
    except Exception as exc:
        traceback.print_exc()
        status,code,detail='execution_failure',23,repr(exc)
    print('adapter wall_seconds %.3f peak_RSS_KiB %d' %
          (time.monotonic()-start,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),flush=True)
    print(f'THERMAL_STATUS {status} {" ".join(detail.splitlines())} checkpoints={root}',flush=True)
    return code


if __name__=='__main__':
    sys.exit(main())
