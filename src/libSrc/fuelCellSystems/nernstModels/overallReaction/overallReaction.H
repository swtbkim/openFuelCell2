/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Sangwoo Kim, Korea Institute of Energy Research
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::nernstModels::overallReaction

Description
    Electrode equilibrium potential taken from the thermodynamics of one
    overall cell reaction instead of the species data of each half-cell.
    The cell voltage

        Ecell(T) = (deltaH0 - T*deltaS0)/(nElectrons*F)

    is evaluated at the local temperature and the fraction split of it is
    assigned to this electrode. Ideal-gas activities of the gas species in
    RxnList, relative to pRef, are added:

        nernst = split*Ecell(T) + R*T/(n*F)*ln(prod((X_i*p/pRef)^nu_i))

    where n and nu_i are the signed coefficients of RxnList. Water does not
    enter the activity term. With split values that differ by one between the
    two electrodes, nernst(air) - nernst(fuel) is Ecell plus the activity
    terms.

    The reaction enthalpy and entropy handed to the energy equation are left
    at zero, so this model contributes no reversible heat.

Usage
    The defaults are those of liquid-water splitting, H2O(l) -> H2 + 1/2 O2.

    \verbatim
    nernstModel
    {
        type        overallReaction;
        deltaH0     285830;
        deltaS0     163.3;
        nElectrons  2;
        split       0.5;
        pRef        101325;
        RxnList     (O2 0.5 H2O -1 e 2);
    }
    \endverbatim

    deltaH0 [J/mol], deltaS0 [J/(mol K)], pRef [Pa]. The other electrode of
    the example takes split -0.5.

SourceFiles
    overallReaction.C
\*---------------------------------------------------------------------------*/

#ifndef overallReaction_H
#define overallReaction_H

#include "NernstModelTemplate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class phaseModel;

namespace nernstModels
{

// * * * * * * * * * * * Class overallReaction Declaration * * * * * * * * * //

template<class Thermo, class OtherThermo>
class overallReaction
:
    public NernstModel<Thermo, OtherThermo>
{
        //- Phase holding the gas species of RxnList
        const phaseModel& phase1_;

        //- Enthalpy change of the overall reaction [J/mol]
        scalar deltaH0_;

        //- Entropy change of the overall reaction [J/(mol K)]
        scalar deltaS0_;

        //- Number of electrons of the overall reaction
        scalar nElectrons_;

        //- Fraction of the cell voltage assigned to this electrode
        scalar split_;

        //- Reference pressure of the gas activities [Pa]
        scalar pRef_;

public:
    //- Runtime type information
    TypeName("overallReaction");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        overallReaction
        (
            const phaseModel& phase1,
            const phaseModel& phase2,
            const dictionary& dict
        );

    //- Destructor
    virtual ~overallReaction();


    // Member Functions

        //- Update the model using the current fields and coefficients.
        virtual void correct();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace nernstModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "overallReaction.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
