#!/usr/bin/env python3

# Find failed task runs and move them

import os
import shutil

indir = 'cromwell-executions'
outdir_failed = 'cromwell-failures'
outdir_copied = 'cromwell-copies'

# drop top directory from path
def path_drop_first(path):
    i = path.find('/') + 1
    if i >= 0:
        return path[i:]
    return None

def path_drop_last(path):
    i = path.rfind('/')
    if i >= 0:
        return path[:i]
    return None


for workflow in os.scandir(indir):
    if not workflow.is_dir(): continue
    for run in os.scandir(workflow.path):
        if not run.is_dir(): continue
        for task in os.scandir(run.path):

            # find failures
            rc_path = os.path.join(task.path, 'execution', 'rc')
            if os.path.isfile(rc_path):
                rc = int(open(rc_path).read().rstrip())
                if rc != 0:
                    # failures
                    print('{}: failed, {}'.format(path_drop_first(task.path), rc))
                    dest = os.path.join(outdir_failed, path_drop_first(path_drop_last(task.path)))
                    if not os.path.exists(dest):
                        os.makedirs(dest)
                    shutil.move(task.path, dest)

            # find cached copies
            cache_path = os.path.join(task.path, 'cacheCopy')
            if os.path.isdir(cache_path):
                print('{}: cached'.format(path_drop_first(task.path)))
                dest = os.path.join(outdir_copied, path_drop_first(path_drop_last(task.path)))
                if not os.path.exists(dest):
                    os.makedirs(dest)
                shutil.move(task.path, dest)
                

