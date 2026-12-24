/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::activationOverpotentialModel

Description
    Common interface and bookkeeping for electrochemical reaction currents.
    Stores kinetics settings, region mappings and each pathway's
    source/Jacobian contribution so repeated corrections preserve the sum of
    shared reactions.

SourceFiles
    activationOverpotentialModel.C
\*---------------------------------------------------------------------------*/

#ifndef activationOverpotentialModel_H
#define activationOverpotentialModel_H

#include "dictionary.H"
#include "dimensionedScalar.H"
#include "HashTable.H"
#include "volFields.H"
#include "regionType.H"
#include "phaseModel.H"
#include "nernstModel.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                           Class activationOverpotentialModel Declaration
\*---------------------------------------------------------------------------*/
class activationOverpotentialModel
{
protected:
        //- Phase
        const phaseModel& phase_;

        //- Dictionary
        dictionary dict_;

        //- Individual electron/ion J, jPrime and jSource contributions.
        // These are registered in the corresponding electrical regions and
        // summed into their shared fields before each potential solve.
        PtrList<volScalarField> chargeFields_;

        //- Activation overpotential [V].
        volScalarField eta_;

        //- Phase change
        //- This is used for the nernst potential
        //- In low-temperature PEMFC/PEMEC, the product and reactant
        //- exist in different phases. The calculation of nernst potential
        //- can be different.
        Switch phaseChange_;

        //- Nernst model
        autoPtr<nernstModel> nernst_;

        //- Active cellZone name.
        //- Where the electrochemical reaction takes place.
        word zoneName_;

        //- Region dictionary
        // for example
        // fluid
        // {
        //     name    air;
        // }
        const dictionary& regions_;

        //- Species dictionary
        // e.g. O2
        // e.g. H2
        const dictionary& species_;

        //- phi names for electric field
        // electron: phi
        // ion: phi
        HashTable<word> phiNames_;

        // Properties
        // relax, alpha, j0, Xref, gamma
        //- Relaxation factor for the model correction.
        scalar relax_;
        //- Electrochemical charge-transfer coefficient.
        scalar alpha_;
        //- Optional transfer coefficient of the anodic (oxidation) branch,
        //  the one that grows with eta > 0. Negative when not specified.
        scalar alphaA_;
        //- Optional transfer coefficient of the cathodic (reduction) branch,
        //  the one that grows with eta < 0. Negative when not specified.
        scalar alphaC_;
        //- Exponent applied to the available phase fraction.
        scalar gamma_;
        //- Reference volumetric exchange-current density [A/m3].
        dimensionedScalar j0_;

        //- Volumetric reaction-current density [A/m3].
        volScalarField j_;

        //- Create nernst model
        void createNernst();

        //- Transfer coefficient of the reaction as written in RxnList, for
        //  the electron coefficient n of that list. An oxidation (n > 0)
        //  takes alphaA and a reduction (n < 0) takes alphaC, so both
        //  keywords keep their meaning when RxnList is reversed between
        //  fuel-cell and electrolysis operation. Falls back to alpha.
        scalar alphaForward(const scalar n) const
        {
            const scalar a = (n > 0) ? alphaA_ : alphaC_;
            return (a > 0) ? a : alpha_;
        }

        //- Transfer coefficient of the reverse of the reaction as written
        //  in RxnList. Falls back to 1 - alpha.
        scalar alphaReverse(const scalar n) const
        {
            const scalar a = (n > 0) ? alphaC_ : alphaA_;
            return (a > 0) ? a : scalar(1) - alpha_;
        }

public:
    //- Runtime type information
    TypeName("activationOverpotentialModel");

    // Declare runtime construction

    //- Declare constructors available through runtime model selection.
    declareRunTimeSelectionTable
    (
        autoPtr,
        activationOverpotentialModel,
        dictionary,
        (const phaseModel& phase, const dictionary& dict),
        (phase, dict)
    );

    // Constructors

        //- Construct the model from field data and dictionary settings.
        activationOverpotentialModel
        (
            const phaseModel& phase,
            const dictionary& dict
        );

    //- Destructor
    virtual ~activationOverpotentialModel();

    // Selectors

        //- Select and construct the model from its configuration.
        static autoPtr<activationOverpotentialModel>
        New(const phaseModel& phase, const dictionary& dict);

    // Member Functions

        //- Names of phi and j
        static const word phiName;
        //- Registry name of the electrochemical reaction-current field.
        static const word jName;

        //- Lookup regionType
        const regionType& region(const word& name) const
        {
            return phase_.mesh().time().lookupObject<regionType>(name);
        }

        //- Dictionary
        const dictionary& dict() const
        {
            return dict_;
        }

        //- Phase change on/off
        const Switch& phaseChange() const
        {
            return phaseChange_;
        }

        //- Nernst model
        const nernstModel& nernst() const
        {
            return nernst_();
        }

        //- Relax factor
        const scalar& relax() const
        {
            return relax_;
        }

        //- Transfer coefficient
        const scalar& alpha() const
        {
            return alpha_;
        }

        //- Regions
        const dictionary& regions() const
        {
            return regions_;
        }

        //- Name of active regions
        const word& zoneName() const
        {
            return zoneName_;
        }

        //- Volumetric exchange-current density [A/m3].
        const dimensionedScalar& j0() const
        {
            return j0_;
        }

        //- Volumetric reaction-current density [A/m3].
        const volScalarField& j() const
        {
            return j_;
        }

        //- Return the volumetric electrochemical current field [A/m3].
        volScalarField& j()
        {
            return j_;
        }

        //- Heat source
        virtual tmp<volScalarField> Qdot() const;

        //- Temperature derivative of the heat source (for linearization)
        virtual tmp<volScalarField> dQdotdT() const;

        //- Update
        virtual void correct() = 0;

        //- Replace this reaction contribution without overwriting other reactions.
        void correctCharge();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
