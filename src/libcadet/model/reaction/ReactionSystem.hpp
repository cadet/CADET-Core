// =============================================================================
//  CADET
//  
//  Copyright © 2008-present: The CADET-Core Authors
//            Please see the AUTHORS.md file.
//  
//  All rights reserved. This program and the accompanying materials
//  are made available under the terms of the GNU Public License v3.0 (or, at
//  your option, any later version) which accompanies this distribution, and
//  is available at http://www.gnu.org/licenses/gpl.html
// =============================================================================

#pragma once

#include "model/reaction/ReactionModelBase.hpp"
#include "model/reaction/ConservedMoieties.hpp"
#include "model/ReactionModel.hpp"
#include "cadet/Exceptions.hpp"
#include "ConfigurationHelper.hpp"
#include "SensParamUtil.hpp"

#include "LoggingUtils.hpp"
#include "Logging.hpp"

#include <iterator>
#include <algorithm>
#include <numeric>
#include <map>
#include <vector>
#include <string>
#include <cstdio>
#include <cctype>
#include <limits>
#include <cmath>
#include <unordered_set>
#include <utility>

namespace cadet
{

namespace model
{

/**
 * @brief Manages reaction models across different phases in a unit operation
 * 
 * The ReactionSystem organizes and manages dynamic reaction models for different
 * phases (cross_phase, solid, bulk, liquid) within a unit operation.
 * It handles configuration, discretization, and memory management of reaction models.
 */
struct ReactionSystem
	{   
        private:
        /**
         * @brief Data structure holding reaction information for a specific phase
         */
        struct PhaseData
        {
            std::vector<IDynamicReactionModel*> dynReactions; //!< Dynamic reactions in the phase
            ConservedMoieties consMoities;
            unsigned int nStates = 0; //!< Number of states of the phase, set by configureDiscretization()

            /**
             * @brief Default constructor initializing phase data with safe defaults
             */
            PhaseData()
            {
                dynReactions = std::vector<IDynamicReactionModel*>{};
            }
        }; 

        //!< Maps phase type strings to their corresponding phase data
        std::map<std::string, PhaseData> _phaseMap = {
            {"cross_phase", PhaseData{}}, 
            {"solid", PhaseData{}},
            {"liquid", PhaseData{}}, // unit liquid phase
        };

        /**
         * @brief Retrieves phase data for a given phase type
         * @param phaseType The type of phase to retrieve data for
         * @return Reference to the phase data
         * @throws InvalidParameterException if phase type is unknown
         */
        PhaseData& getPhaseData(const std::string& phaseType)
        {
            auto phase = _phaseMap.find(phaseType);
            if (phase == _phaseMap.end())
                throw InvalidParameterException("Unknown phase type: " + phaseType);

            return phase->second;
        }

        /**
         * @brief Const version of getPhaseData
         * @param phaseType The type of phase to retrieve data for
         * @return Const reference to the phase data
         * @throws InvalidParameterException if phase type is unknown
         */
        const PhaseData& getPhaseData(const std::string& phaseType) const
        {
            auto phase = _phaseMap.find(phaseType);
            if (phase == _phaseMap.end())
                throw InvalidParameterException("Unknown phase type: " + phaseType);

            return phase->second;
        }

        public:

        /**
         * @brief Checks if any reactions are present in the system
         * @return True if at least one reaction exists, false otherwise
         */
        bool hasReactions()
        {
            for(const auto& phasePair : _phaseMap)
            {
                const auto& dynReactions = phasePair.second.dynReactions;
                if (!dynReactions.empty())
                {
                    for (const auto* reaction : dynReactions)
                    {
                        if (reaction != nullptr)
                        {
                            return true;
                        }
                    }
                }
            }
            return false;
        }

        /**
         * @brief Adds a dynamic reaction model to a specific phase
         * @param phaseType The phase type to add the reaction to
         * @param reactionModel Pointer to the dynamic reaction model to add
         */
        void addReactionModel(const std::string& phaseType, IDynamicReactionModel* reactionModel)
        {
            auto& dynReactions = getDynReactionVector(phaseType);
            dynReactions.push_back(reactionModel);
        }
        
        /**
         * @brief Gets const reference to dynamic reaction vector for a phase
         * @param phase_type The phase type to retrieve reactions for
         * @return Const reference to the vector of dynamic reaction models
         */
        const std::vector<IDynamicReactionModel*>& getDynReactionVector(const std::string& phase_type) const
        {
            return getPhaseData(phase_type).dynReactions;
        }

        /**
         * @brief Gets mutable reference to dynamic reaction vector for a phase
         * @param phase_type The phase type to retrieve reactions for
         * @return Mutable reference to the vector of dynamic reaction models
         */
        std::vector<IDynamicReactionModel*>& getDynReactionVector(const std::string& phase_type) 
        {
            return getPhaseData(phase_type).dynReactions;
        }

        const ConservedMoieties& conservedMoieties(const std::string& phaseType) const
        {
            return getPhaseData(phaseType).consMoities;
        }

        ConservedMoieties& conservedMoieties(const std::string& phaseType)
        {
            return getPhaseData(phaseType).consMoities;
        }
                
        /**
         * @brief Configures the dimensions of the dynamic reaction vector for a phase
         * @param phaseType The phase type to configure
         * @param numReac Number of reactions to allocate space for
         */
        void configureDimensions(const std::string& phaseType, unsigned int numReac)
        {
            auto& reactionVector = getPhaseData(phaseType).dynReactions;
            reactionVector.resize(numReac, nullptr);
        }


        /**
         * @brief Configures discretization for reaction models in a specific phase
         * @param phaseType The phase type to configure
         * @param nReactions Number of reactions to configure, as read from NREAC_<PHASE>
         * @param nComp Number of components
         * @param nBound Array of bound states per component
         * @param boundOffset Array of bound state offsets per component
         * @param paramProvider Parameter provider for configuration
         * @param helper Configuration helper for creating reaction models
         * @return True if configuration succeeded, false otherwise
         */
        bool configureDiscretization(std::string phaseType, int nReactions, unsigned int nComp, unsigned int* nBound, unsigned int* boundOffset,  IParameterProvider& paramProvider, const IConfigHelper& helper)
	    {
            // The count is taken as unsigned below, where a negative value read from the input
            // would turn into a huge number of reaction groups to look for
            if (nReactions < 0)
            {
                std::string field = "NREAC_" + phaseType;
                std::transform(field.begin(), field.end(), field.begin(), [](unsigned char c) { return std::toupper(c); });
                throw InvalidParameterException("Field " + field + " has to be non-negative, but is " + std::to_string(nReactions));
            }

            auto& dynReaction = getDynReactionVector(phaseType);
            configureDimensions(phaseType, nReactions);

            // A solid phase reaction acts on the bound states, every other phase on the components
            getPhaseData(phaseType).nStates = (phaseType == "solid") && nBound
                ? std::accumulate(nBound, nBound + nComp, 0u)
                : nComp;

            bool reactionConfSuccess = true;
            // Determine the number of reactions to configure
            const unsigned int nReac = nReactions;

            // Configure each reaction model
            for (unsigned int i = 0; i < nReac; ++i)
            {                    
                char reactionKey[32];
                snprintf(reactionKey, sizeof(reactionKey), "%s_reaction_%03d", phaseType.c_str(), i);


                paramProvider.pushScope(reactionKey); //scope reaction_xxx

                // Check if reaction type is specified
                if (!paramProvider.exists("TYPE"))
                {
                    paramProvider.popScope(); //scope reaction_xxx
                    throw InvalidParameterException("Missing 'type' parameter for " + std::string(reactionKey));
                }

                // Create reaction model based on type
                std::string reactionType = paramProvider.getString("TYPE");
                dynReaction[i] = helper.createDynamicReactionModel(reactionType);

                // Validate reaction model creation
                if (!dynReaction[i]) 
                {
                    paramProvider.popScope(); //scope reaction_xxx
                    throw InvalidParameterException("Unknown dynamic reaction model " + reactionType +
                        " for " + reactionKey);
                }

                // Configure the reaction model discretization
                reactionConfSuccess = dynReaction[i]->configureModelDiscretization(paramProvider, nComp, nBound, boundOffset) && reactionConfSuccess;

                // Handle configuration failure
                if (!reactionConfSuccess) 
                {
                    paramProvider.popScope(); //scope reaction_xxx
                    throw InvalidParameterException("Failed to configure reaction model " + reactionType +
                        " for " + reactionKey);
                }

                paramProvider.popScope(); //scope reaction_xxx
            }
            
            return reactionConfSuccess;
	    }

        /**
         * @brief Configures reaction models for a specific phase and particle type
         * @details If any reaction of the phase is declared to be in rapid equilibrium
         *          (@c IS_KINETIC = 0), the conserved-moiety reformulation is set up right after the
         *          reaction models themselves, and the configuration is rejected when either the phase
         *          or the hosting unit operation cannot solve it.
         * @param phaseType The phase type to configure
         * @param parType The particle type index
         * @param unitOpIdx Unit operation index
         * @param paramProvider Parameter provider for configuration
         * @param uoImplementsReqReactions Whether the hosting unit operation implements rapid-equilibrium
         *        reactions for this phase. Passing @c true asserts that the host applies the
         *        conserved-moiety transform next to its transport operators in all three places that
         *        touch the state: residual, Jacobian and consistent initialization. ColumnModel1D is the
         *        reference implementation.
         * @param rankTol Tolerance on the singular values determining the stoichiometric rank
         * @return True if configuration succeeded, false otherwise
         * @throws InvalidParameterException if a rapid-equilibrium reaction is not supported here
         */
        bool configure(std::string phaseType, unsigned int parType, unsigned int unitOpIdx, IParameterProvider& paramProvider, bool uoImplementsReqReactions, double rankTol = 1e-14)
        {
            auto& dynReaction = getDynReactionVector(phaseType);
            bool dynReactionConfSuccess = true;
             
            // Determine the number of reactions to configure
            const unsigned int nReac = dynReaction.size();
            // Configure each reaction
            for (unsigned int reac = 0; reac < nReac; ++reac)
            {
                if (!dynReaction[reac])
                    continue;

                // Only reactions that require configuration read an input group of their own
                if (dynReaction[reac]->requiresConfiguration())
                {
                    // Create reaction scope key
                    char reactionKey[32];
                    snprintf(reactionKey, sizeof(reactionKey), "%s_reaction_%03d", phaseType.c_str(), reac);
                    paramProvider.pushScope(reactionKey); //scope reaction_xxx

                    // Configure the reaction model
                    dynReactionConfSuccess = dynReaction[reac]->configure(paramProvider, unitOpIdx, parType) && dynReactionConfSuccess;

                    paramProvider.popScope();//scope reaction_xxx
                }

                // Tell the freshly registered parameters which group they belong to, so that the
                // local reaction indices of two groups no longer address the same parameter
                dynReaction[reac]->setReactionGroupIndex(reac);
            }

            if (hasEquilibriumReactions(phaseType))
            {
                requireEquilibriumSupport(phaseType, unitOpIdx, uoImplementsReqReactions);
                dynReactionConfSuccess = configureConservedMoities(phaseType, getPhaseData(phaseType).nStates, rankTol) && dynReactionConfSuccess;
            }

            return dynReactionConfSuccess;
        }

        /**
         * @brief Finds the reaction group of a phase that holds a parameter
         * @details Every group writes its index into the section field of its parameter ids, see
         *          IDynamicReactionModel::setReactionGroupIndex(). A request that names a group is
         *          answered by that group alone. A request that leaves the field at @c SectionIndep,
         *          which is what @c SENS_SECTION = @c -1 reads as, is answered by the one group that
         *          holds the parameter. With a single group, the only case before reaction groups
         *          were introduced, that is always the group asked for.
         * @param [in] phaseType Phase to search
         * @param [in] pId Parameter id, with or without a group index
         * @param [out] resolved Parameter id of the group that was found, carrying its group index
         * @return The group that holds the parameter, or @c nullptr if no group of the phase does
         * @throws InvalidParameterException if the request names no group and several groups hold it
         */
        IDynamicReactionModel* findReactionGroup(const std::string& phaseType, const ParameterId& pId, ParameterId& resolved)
        {
            const auto& dynReaction = getDynReactionVector(phaseType);

            IDynamicReactionModel* found = nullptr;
            unsigned int foundGroup = 0;

            for (unsigned int reac = 0; reac < dynReaction.size(); ++reac)
            {
                if (!dynReaction[reac])
                    continue;

                ParameterId candidate = pId;
                if (pId.section == SectionIndep)
                    candidate.section = static_cast<SectionIdx>(reac);
                else if (static_cast<unsigned int>(pId.section) != reac)
                    continue;

                if (!dynReaction[reac]->hasParameter(candidate))
                    continue;

                if (found)
                    throw InvalidParameterException("Parameter " + to_string(pId) + " is held by the reaction groups "
                        + std::to_string(foundGroup) + " and " + std::to_string(reac) + " of the " + phaseType
                        + " phase; name the reaction group in SENS_SECTION");

                found = dynReaction[reac];
                foundGroup = reac;
                resolved = candidate;
            }

            return found;
        }

        /**
         * @brief Sets the value of a parameter of a reaction group of a phase
         * @param [in] phaseType Phase to search
         * @param [in] pId Parameter id, see findReactionGroup()
         * @param [in] value Value of the parameter
         * @return @c true if the parameter was set, otherwise @c false
         */
        template <typename param_t>
        bool setParameter(const std::string& phaseType, const ParameterId& pId, param_t value)
        {
            ParameterId resolved = pId;
            IDynamicReactionModel* const group = findReactionGroup(phaseType, pId, resolved);

            return group && group->setParameter(resolved, value);
        }

        /**
         * @brief Sets the value of a parameter of a reaction group of a phase that is sensitive
         * @param [in] phaseType Phase to search
         * @param [in] pId Parameter id, see findReactionGroup()
         * @param [in] value Value of the parameter
         * @param [in] sensParams Set of sensitive parameters
         * @return @c true if the parameter was set, otherwise @c false
         */
        bool setSensitiveParameterValue(const std::string& phaseType, const ParameterId& pId, double value, const std::unordered_set<active*>& sensParams)
        {
            ParameterId resolved = pId;
            IDynamicReactionModel* const group = findReactionGroup(phaseType, pId, resolved);
            if (!group)
                return false;

            active* const param = group->getParameter(resolved);
            if (!param || !contains(sensParams, param))
                return false;

            param->setValue(value);
            return true;
        }

        /**
         * @brief Makes a parameter of a reaction group of a phase sensitive
         * @param [in] phaseType Phase to search
         * @param [in] pId Parameter id, see findReactionGroup()
         * @param [in] adDirection AD direction assigned to the parameter
         * @param [in] adValue Value of the AD seed
         * @param [in,out] sensParams Set of sensitive parameters
         * @return @c true if the parameter was made sensitive, otherwise @c false
         */
        bool setSensitiveParameter(const std::string& phaseType, const ParameterId& pId, unsigned int adDirection, double adValue, std::unordered_set<active*>& sensParams)
        {
            ParameterId resolved = pId;
            IDynamicReactionModel* const group = findReactionGroup(phaseType, pId, resolved);
            if (!group)
                return false;

            active* const param = group->getParameter(resolved);
            if (!param)
                return false;

            sensParams.insert(param);
            param->setADValue(adDirection, adValue);
            return true;
        }

        /**
         * @brief Builds the conserved-moiety reformulation for the quasi-stationary reactions of a phase
         * @details Computes the left nullspace of the stoichiometry of the phase's equilibrium reactions,
         *          which trades their state rows for conserved-moiety rows plus algebraic equilibrium
         *          equations.
         *
         *          Called by configure() whenever a phase holds a rapid-equilibrium reaction, after
         *          requireEquilibriumSupport() has established that phase and hosting unit operation can
         *          solve it. The host then has to apply the transform alongside its transport operators
         *          in all three places that touch the state (residual, Jacobian and consistent
         *          initialization) or the reaction is still solved incorrectly. ColumnModel1D is the
         *          reference implementation.
         * @param [in] phaseType Phase to configure, must not be "cross_phase"
         * @param [in] nStates Number of states of the phase (components, or total bound states for solid)
         * @param [in] rankTol Tolerance on the singular values determining the stoichiometric rank
         * @return True if configuration succeeded, false otherwise
         * @throws InvalidParameterException for "cross_phase", for redundant equilibrium reactions, or
         *         for a reformulation that does not close the system
         */
        bool configureConservedMoities(const std::string& phaseType, unsigned int nStates, double rankTol)
        {
            if (phaseType == "cross_phase")
                throw InvalidParameterException("Conserved moieties are not supported for cross_phase reactions");

            auto& phase = getPhaseData(phaseType);
            auto& cm = phase.consMoities;
            
            unsigned int totalCols = 0;
            for (const auto* reaction : phase.dynReactions)
            {
                if (!reaction)
                    continue;
                
                totalCols += reaction->numReactions();
            }
            Eigen::MatrixXd S(nStates, totalCols);
            S.setZero();
            std::vector<bool> eqReactionFlags(totalCols);

            unsigned int colOffset = 0;
            for (const auto* reaction : phase.dynReactions)
            {
                if (!reaction)
                    continue;
                const unsigned int nReac = reaction->numReactions();
                
                for (unsigned int r = 0; r < nReac; ++r)
                {
                    eqReactionFlags[colOffset + r]  = reaction->isInEquilibrium(r);
                    if (!eqReactionFlags[colOffset + r])
                        continue;

                    if (!reaction->supportsConservedMoieties())
                        throw InvalidParameterException("Reaction model does not support conserved moieties");

                    for (unsigned int s = 0; s < nStates; ++s)
                    {
                        S(s, colOffset + r) = reaction->getStoichiometry(s, r);
                    }
                }

                colOffset += nReac;
            }

            bool conservedMoitiesSuccess = cm.configure(nStates, eqReactionFlags, S, rankTol);

            if (cm.hasRapidEquilibrium())
            {
                if (cm.numMoieties() + cm.numEquilibriumReactions() != nStates)
                {
                    throw InvalidParameterException("ReactionSytem configureConservedMoities(): equilibrium reactions require numMoieties + numEquilibriumReactions == nComp");
                }
            }

            return conservedMoitiesSuccess;
        }

        /**
         * @brief Checks whether a phase contains reactions that are declared quasi-stationary
         * @param phaseType The phase type to inspect
         * @return True if at least one reaction of the phase is in equilibrium, false otherwise
         */
        bool hasEquilibriumReactions(const std::string& phaseType) const
        {
            for (const auto* reaction : getPhaseData(phaseType).dynReactions)
            {
                if (!reaction)
                    continue;

                const unsigned int nReac = reaction->numReactions();
                for (unsigned int r = 0; r < nReac; ++r)
                {
                    if (reaction->isInEquilibrium(r))
                        return true;
                }
            }
            return false;
        }

        /**
         * @brief Rejects quasi-stationary reactions in phases the hosting model cannot solve
         * @details Quasi-stationary reactions turn the reaction terms of a phase into algebraic
         *          equations, which requires the conserved-moiety reformulation set up by
         *          configureConservedMoities(). A hosting model that does not call it for a phase
         *          only evaluates kinetic reaction fluxes, so a quasi-stationary reaction would be
         *          dropped from the residual without anything taking its place. Reject such a
         *          configuration instead of silently returning the solution of a system in which
         *          the reaction does not happen.
         *
         *          The reformulation replaces the balance equations of the participating states, so it
         *          has to be carried by the hosting unit operation as well. Both conditions are checked
         *          here: the phase has to be one the reformulation is implemented for, and the host has
         *          to declare that it implements it.
         * @param phaseType The phase holding the rapid-equilibrium reactions
         * @param unitOpIdx Unit operation index, used in the error message
         * @param uoImplementsReqReactions Whether the hosting unit operation implements the reformulation
         * @throws InvalidParameterException if rapid-equilibrium reactions are unsupported here
         */
        void requireEquilibriumSupport(const std::string& phaseType, unsigned int unitOpIdx, bool uoImplementsReqReactions) const
        {
            const std::string where = "the " + phaseType + " phase of unit operation " + std::to_string(unitOpIdx);

            if (!isPhaseEquilibriumCapable(phaseType))
                throw InvalidParameterException("Rapid-equilibrium reactions (IS_KINETIC = 0) are not implemented for " + where
                    + ". Use kinetic reactions instead.");

            if (!uoImplementsReqReactions)
                throw InvalidParameterException("Rapid-equilibrium reactions (IS_KINETIC = 0) are not supported by " + where
                    + ". Use kinetic reactions instead, or see the documentation for the unit operations that support them.");
        }

        /**
         * @brief Returns whether the conserved-moiety reformulation is implemented for a phase
         * @details Independent of the hosting unit operation. A cross phase reaction couples a bulk
         *          equation to a boundary condition and a solid phase reaction has no transport of its
         *          own, so neither is covered by the reformulation.
         */
        static bool isPhaseEquilibriumCapable(const std::string& phaseType) CADET_NOEXCEPT
        {
            return phaseType == "liquid";
        }

        /**
         * @brief Sets workspace requirements for all reaction models across all phases
         * @param phaseType The phase type to configure
         * @param nComp Number of components
         * @param strideBound Stride of bound states
         * @param lms Linear memory sizer to configure workspace requirements
         */
        void setWorkspaceRequirements(std::string phaseType, unsigned int nComp, unsigned int const strideBound, LinearMemorySizer& lms) const
        {
            auto& dynReactionVector = getDynReactionVector(phaseType);
            for (unsigned int i = 0; i < dynReactionVector.size(); i++)
            {
                if (dynReactionVector[i] && dynReactionVector[i]->requiresWorkspace())
                {
                    lms.fitBlock(dynReactionVector[i]->workspaceSize(nComp, strideBound, nullptr));
                }
            }
        }

        /**
         * @brief Clears and deletes all dynamic reaction models in all phases
         * Properly deallocates memory and resets vectors to safe state
         */
		void clearDynamicReactionModels()
		{
			for (auto& phase: _phaseMap)
			{
				auto& dynReactionVector = getDynReactionVector(phase.first);
                // Delete all reaction model pointers
				for (auto* reac: dynReactionVector) 
				{
					delete reac;
				}
                // Clear vector and reset to safe initial state
				dynReactionVector.clear();
				getPhaseData(phase.first).consMoities.clear();
            }
		}

        /**
         * @brief Empties all reaction vectors without deleting the models
         * Used for cleanup without memory deallocation
         */
        void empty()
        {
            for (auto& phase : _phaseMap)
            {
                auto& dynReacVec = getPhaseData(phase.first).dynReactions;
                dynReacVec.clear();
                dynReacVec.resize(1, nullptr);
                getPhaseData(phase.first).consMoities.clear();
            }
        }

        void getAllParameterValues(std::unordered_map<ParameterId, double>& data)
        {
            for (const auto& phasePair : _phaseMap)
            {
                const std::vector<IDynamicReactionModel*>& dynReactions = phasePair.second.dynReactions;
                for (const auto* reaction : dynReactions)
                {
                    if (reaction)
                    {
                        const std::unordered_map<ParameterId, double> localData = reaction->getAllParameterValues();
                        for (const auto& pair : localData)
                            data[pair.first] = pair.second;
                    }
                }
            }
        }

        double getParameterDouble(const ParameterId& pId) const
        {
            for (const auto& phasePair : _phaseMap)
            {
                const std::vector<IDynamicReactionModel*>& dynReactions = phasePair.second.dynReactions;
                for (const auto* reaction : dynReactions)
                {
                    if (reaction)
                    {
                        active const* const val = const_cast<IDynamicReactionModel*>(reaction)->getParameter(pId);
                        if (val)
                        {
                            return static_cast<double>(*val);
                        }
                    }
                }
            }
            
            // Not found - return NaN
            return std::numeric_limits<double>::quiet_NaN();
        }

        bool hasParameter(const ParameterId& pId) const
        {
            for (const auto& phasePair : _phaseMap)
            {
                const std::vector<IDynamicReactionModel*>& dynReactions = phasePair.second.dynReactions;
                for (const auto* reaction : dynReactions)
                {
                    if (reaction && const_cast<IDynamicReactionModel*>(reaction)->hasParameter(pId))
                        return true;
                }
            }
            return false;
        }

        template <typename param_t>
        bool setParameter(const ParameterId& pId, param_t value)
        {
            for (auto& phasePair : _phaseMap)
            {
                std::vector<IDynamicReactionModel*>& dynReactions = phasePair.second.dynReactions;
                for (auto* reaction : dynReactions)
                {
                    if (reaction && reaction->setParameter(pId, value))
                        return true;
                }
            }
            return false;
        }

        bool setSensitiveParameterValue(const ParameterId& pId, double value, const std::unordered_set<active*>& sensParams)
        {
            for (auto& phasePair : _phaseMap)
            {
                std::vector<IDynamicReactionModel*>& dynReactions = phasePair.second.dynReactions;
                for (auto* reaction : dynReactions)
                {
                    if (!reaction)
                        continue;

                    active* const val = reaction->getParameter(pId);
                    if (val && contains(sensParams, val))
                    {
                        val->setValue(value);
                        return true;
                    }
                }
            }
            return false;
        }

        bool setSensitiveParameter(const ParameterId& pId, unsigned int adDirection, double adValue, std::unordered_set<active*>& sensParams)
        {
            for (auto& phasePair : _phaseMap)
            {
                std::vector<IDynamicReactionModel*>& dynReactions = phasePair.second.dynReactions;
                for (auto* reaction : dynReactions)
                {
                    if (!reaction)
                        continue;

                    active* const paramReaction = reaction->getParameter(pId);
                    if (paramReaction)
                    {
                        // Register parameter and set AD seed / direction
                        sensParams.insert(paramReaction);
                        paramReaction->setADValue(adDirection, adValue);
                        return true;
                    }
                }
            }
            return false;
        }

        /**
         * @brief Default constructor - initializes phase map with default values
         */
        ReactionSystem(){ }

        /**
         * @brief Creates and configures a new ReactionSystem for each particle type
         * @param reacParticle Vector to hold the created ReactionSystem pointers
         */
        static void create(std::vector<ReactionSystem*>& reacParticle)
        {
            for (unsigned int par = 0; par < reacParticle.size(); par++)
            {
                reacParticle[par] = new ReactionSystem();
            }
        }
        /**
         * @brief Destructor - cleans up dynamic reaction models
         */
        ~ReactionSystem()
        {
            clearDynamicReactionModels();
        }

	};



} // namespace model
} // namespace cadet
