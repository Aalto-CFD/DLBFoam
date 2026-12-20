#!/bin/bash
NC='\e[0m' # No Color
GREEN='\e[1;32m'
YELLOW='\e[1;33m'
DARKGRAY='\e[1;30m'
RED='\e[1;31m'

echo -e "${YELLOW}Validate ISAT-DLBFoam coupling on a chemFoam test:${DARKGRAY}"

# Source tutorial run functions
. $WM_PROJECT_DIR/bin/tools/RunFunctions

# Redirect all output to /dev/null
exec 3>&1 4>&2
exec > /dev/null 2>&1

rm -rf gri
cp -r $WM_PROJECT_DIR/test/chemistry/gri .

cd gri

    application=$(getApplication)

    runApplication chemkinToFoam \
                chemkin/chem.inp chemkin/therm.dat chemkin/transportProperties \
                constant/reactions constant/speciesThermo

    # Set ISAT
    sed -i '/chemistry       on;/a#includeEtc     "caseDicts/solvers/chemistry/TDAC/chemistryPropertiesFlame.cfg"\n#remove         reduction' constant/chemistryProperties
    foamDictionary -expand -entry tabulation/tolerance -set 1e-5 constant/chemistryProperties

    # Test standard implementation
    runApplication -s standard chemFoam
    cp chemFoam.out chemFoam_standard.out
    (cd validation && ./Allrun $*)
    cp validation/OF_vs_CHEMKINII.eps OF_vs_CHEMKINII_standard.eps

    # Test DLB
    foamDictionary -entry libs -set '("libchemistryModel_DLB.so" )' system/controlDict
    foamDictionary -entry loadbalancing -set {} constant/chemistryProperties
    foamDictionary -entry loadbalancing/active -add false constant/chemistryProperties
    foamDictionary -entry refmapping -set {} constant/chemistryProperties
    foamDictionary -entry refmapping/active -add false constant/chemistryProperties

    foamDictionary -entry type -add loadBalanced constant/chemistryProperties
    rm -f chemFoam.out
    runApplication -s DLB chemFoam
    cp chemFoam.out chemFoam_DLB.out
    (cd validation && ./Allrun $*)
    cp validation/OF_vs_CHEMKINII.eps OF_vs_CHEMKINII_DLB_ISAT.eps

    # Re-enable output for the unit test
    exec 1>&3 2>&4
    exec 3>&- 4>&-

    # Unit test to compare outputs
    status=0
    for s in standard DLB
    do
        if ! grep -q '^End' log.chemFoam.$s \
            || [ ! -f chemFoam_$s.out ] \
            || [ "$(grep -vc '^#' chemFoam_$s.out)" -lt 2 ]
        then
            echo -e "${RED}FAILED. chemFoam ($s) did not complete.${NC}"
            status=1
        fi
    done

    if [ $status -eq 0 ] && diff chemFoam_standard.out chemFoam_DLB.out > /dev/null
    then
         echo -e "${GREEN}PASSED.${NC}"
    else
        [ $status -eq 0 ] && echo -e "${RED}FAILED. Check the ISAT-DLBFoam implementation.${NC}"
        status=1
    fi

cd ../

[ $status -eq 0 ] && rm -rf gri
exit $status
