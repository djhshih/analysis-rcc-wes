#!/bin/bash

ls -d ../ascat-unmatched/*/ | cut -d'/' -f3- | sed "s/\///g" > samples.vtr

djobs samples.vtr ./macni.sh

