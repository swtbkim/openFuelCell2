/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::batteryCoupling

Description
    Isothermal lithium-ion battery. The owned battery module runs its own
    coupling loop with at most nCouplingIter iterations and its own
    tolerance; couplingTolerance is not used. The main temperature equation
    is skipped.

SourceFiles
    batteryCoupling.C
\*---------------------------------------------------------------------------*/

#ifndef batteryCoupling_H
#define batteryCoupling_H

#include "couplingModel.H"

namespace Foam
{

class lithiumIonBattery;

/*---------------------------------------------------------------------------*\
                       Class batteryCoupling Declaration
\*---------------------------------------------------------------------------*/

class batteryCoupling
:
    public couplingModel
{
        //- Battery module; destroyed before its sub-meshes.
        autoPtr<lithiumIonBattery> battery_;

public:
    //- Runtime type information
    TypeName("battery");

    // Constructors
        //- Take ownership of the constructed battery module.
        batteryCoupling
        (
            regionTypeList& regions,
            autoPtr<lithiumIonBattery>&& battery
        );

    //- Destructor
    virtual ~batteryCoupling();

    // Member Functions
        //- Advance the battery for one physical time step.
        virtual void solve(const label nCouplingIter, const scalar tolerance);

        //- The battery prescribes temperature instead of heat.
        virtual bool isothermal() const
        {
            return true;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
