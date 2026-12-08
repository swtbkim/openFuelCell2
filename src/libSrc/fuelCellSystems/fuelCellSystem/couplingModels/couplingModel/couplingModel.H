/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::couplingModel

Description
    Per-time-step electrochemical coupling strategy owned by fuelCellSystem.
    The strategy advances the sub-mesh models between mapFromCell() and
    mapToCell(), may add independently assembled heat to the main mesh and
    reports whether the main temperature equation is skipped.

    New() selects the battery strategy when constant/cellProperties contains
    battery, the surface strategy when it contains surfaceElectroChemistry,
    and volume electrochemistry otherwise. Battery and surface mode are
    mutually exclusive.

SourceFiles
    couplingModel.C
\*---------------------------------------------------------------------------*/

#ifndef couplingModel_H
#define couplingModel_H

#include "autoPtr.H"
#include "dictionary.H"
#include "fvMesh.H"
#include "typeInfo.H"

namespace Foam
{

class fuelCellSystem;
class regionTypeList;

/*---------------------------------------------------------------------------*\
                       Class couplingModel Declaration
\*---------------------------------------------------------------------------*/

class couplingModel
{
protected:
        //- Sub-mesh models advanced by this strategy.
        regionTypeList& regions_;

public:
    //- Runtime type information
    TypeName("couplingModel");

    // Constructors
        //- Construct for the declared sub-mesh models.
        explicit couplingModel(regionTypeList& regions);

    //- Destructor
    virtual ~couplingModel() = default;

    // Selectors
        //- Select from the main cellProperties after all sub-meshes exist.
        static autoPtr<couplingModel> New
        (
            const fvMesh& mesh,
            const dictionary& cellProperties,
            regionTypeList& regions
        );

    // Member Functions
        //- Refresh regional state without advancing equations.
        virtual void correct();

        //- Advance one time step with at most nCouplingIter outer iterations;
        //  stop early when the potential changes by less than tolerance [V].
        virtual void solve
        (
            const label nCouplingIter,
            const scalar tolerance
        ) = 0;

        //- Add heat assembled outside the sub-mesh mapping to the main mesh.
        virtual void addHeat(fuelCellSystem&) const
        {}

        //- Report whether the strategy prescribes the main temperature.
        virtual bool isothermal() const
        {
            return false;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
