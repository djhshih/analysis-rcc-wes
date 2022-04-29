ls -1 ../bam/*.bam > samples.vtr

# copy data from sub-project
ln ../../rcc-wes-14/picard/*.hsmetrics .
mkdir -p log
ln ../../rcc-wes-14/picard/log/* log/
