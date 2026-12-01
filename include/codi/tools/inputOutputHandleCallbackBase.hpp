/*
 * CoDiPack, a Code Differentiation Package
 *
 * Copyright (C) 2015-2026 Chair for Scientific Computing (SciComp), RPTU University Kaiserslautern-Landau
 * Homepage: http://scicomp.rptu.de
 * Contact:  Prof. Nicolas R. Gauger (codi@scicomp.uni-kl.de)
 *
 * Lead developers: Max Sagebaum, Johannes Blühdorn (SciComp, RPTU University Kaiserslautern-Landau)
 *
 * This file is part of CoDiPack (http://scicomp.rptu.de/software/codi).
 *
 * CoDiPack is free software: you can redistribute it and/or
 * modify it under the terms of the GNU General Public License
 * as published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * CoDiPack is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty
 * of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 *
 * See the GNU General Public License for more details.
 * You should have received a copy of the GNU
 * General Public License along with CoDiPack.
 * If not, see <http://www.gnu.org/licenses/>.
 *
 * For other licensing options please contact us.
 *
 * Authors:
 *  - SciComp, RPTU University Kaiserslautern-Landau:
 *    - Max Sagebaum
 *    - Johannes Blühdorn
 *    - Former members:
 *      - Tim Albring
 */
#pragma once

#include <fstream>
#include <iostream>
#include <vector>

#include "../config.h"
#include "../misc/macros.hpp"
#include "../tapes/interfaces/fullTapeInterface.hpp"
#include "../tapes/statementEvaluators/statementEvaluatorInterface.hpp"

/** \copydoc codi::Namespace */
namespace codi {

  /**
   * @brief Helper class for iterating or changing the identifiers of a tape.
   *
   * This class implements the CallbacksInterface and can be used in a custom tape evaluation.
   *
   * Implementations may overwrite these methods:
   *  - applyToInput
   *  - applyPostInputLogic
   *  - applyToOutput
   *  - applyPostOutputLogic
   *
   *  They are called in the same order as listed above. See the method documentation for further information.
   *
   *  @tparam T_Tape  Tape tape on which the modification is applied.
   *  @tparam T_Impl  Final implementation of the modification.
   */
  template<typename T_Tape, typename T_Impl>
  struct InputOutputHandleCallbackBase : public CallbacksInterface<typename T_Tape::Real, typename T_Tape::Identifier> {
      using Tape = CODI_DD(T_Tape, CODI_DEFAULT_TAPE);            ///< See InputOutputHandleCallbackBase.
      using Impl = CODI_DD(T_Impl, InputOutputHandleCallbackBase);  ///< See InputOutputHandleCallbackBase.

      using Real = typename Tape::Real;              ///< See FullTapeInterface.
      using Identifier = typename Tape::Identifier;  ///< See FullTapeInterface.
      using EvalHandle = typename Tape::EvalHandle;  ///< See FullTapeInterface.

    protected:

      Tape& tape;  ///< Tape to use.
      Real* primals = nullptr;  ///< Primal vector if primal value tape.

    public:

      /// Constructor.
      InputOutputHandleCallbackBase(Tape& tape) : tape(tape) {
        if constexpr (codi::TapeTraits::isPrimalValueTape<Tape>) {
          primals = tape.getPrimalVector();
        }
      }

      /// Called for each input of each statement or low level function.
      CODI_INLINE void applyToInput(Identifier& id) {
        CODI_UNUSED(id);
        // Empty
      }

      /// Called for each output of each statement or low level function.
      CODI_INLINE void applyToOutput(Identifier& id) {
        CODI_UNUSED(id);
        // Empty
      }

      /// Called after \c applyToInput has been called for all inputs.
      CODI_INLINE void applyPostInputLogic() {
        // Empty
      }

      /// Called after \c applyToOutput has been called for all outputs.
      CODI_INLINE void applyPostOutputLogic() {
        // Empty
      }

    private:

      /// Helper function for low level function inputs.
      static void applyToInput_func(Identifier* id, InputOutputHandleCallbackBase* data) {
        data->cast().applyToInput(*id);
      }

      /// Helper function for low level function outputs.
      static void applyToOutput_func(Identifier* id, InputOutputHandleCallbackBase* data) {
        data->cast().applyToOutput(*id);
      }

    public:

      /// Implementation of CallbacksInterface::handleStatement for Jacobian tapes.
      ///
      /// Calls applyToInput for all inputs, then applyPostInputLogic, afterwards applyToOutput, and finally
      ///  applyPostOutputLogic.
      CODI_INLINE void handleStatement(Identifier& lhsIndex, codi::Config::ArgumentSize const& size,
                                       Real const* jacobians, Identifier* rhsIdentifiers) {
        CODI_UNUSED(jacobians);

        Impl& impl = cast();

        for (codi::Config::ArgumentSize i = 0; i < size; i += 1) {
          impl.applyToInput(rhsIdentifiers[i]);
        }
        impl.applyPostInputLogic();

        impl.applyToOutput(lhsIndex);
        impl.applyPostOutputLogic();
      }

      /// Implementation of CallbacksInterface::handleStatement for primal value tapes.
      ///
      /// Calls applyToInput for all inputs, then applyPostInputLogic, afterwards applyToOutput, and finally
      ///  applyPostOutputLogic.
      CODI_INLINE void handleStatement(EvalHandle const& evalHandle, codi::Config::ArgumentSize const& nPassiveValues,
                                       size_t& linearAdjointPosition, char* stmtData) {
        using StatementEvaluator = typename Tape::StatementEvaluator;

        Impl& impl = cast();

        codi::WriteInfo writeInfo;
        StatementEvaluator::template call<codi::StatementCall::WriteInformation, Tape>(evalHandle, writeInfo, primals,
                                                                                       nPassiveValues, stmtData);

        StatementEvaluator::template call<codi::StatementCall::IterateInputs, Tape>(
            evalHandle, linearAdjointPosition, reinterpret_cast<void (*)(Identifier*, void*)>(applyToInput_func), this,
            nPassiveValues, stmtData);
        impl.applyPostInputLogic();

        StatementEvaluator::template call<codi::StatementCall::IterateOutputs, Tape>(
            evalHandle, linearAdjointPosition, reinterpret_cast<void (*)(Identifier*, void*)>(applyToOutput_func), this,
            nPassiveValues, stmtData);
        impl.applyPostOutputLogic();

        if (Tape::LinearIndexHandling) {
          linearAdjointPosition += writeInfo.numberOfOutputArguments;
        }
      }

      /// Implementation of CallbacksInterface::handleLowLevelFunction.
      ///
      /// Calls applyToInput for all inputs, then applyPostInputLogic, afterwards applyToOutput for all outputs, and
      /// finally applyPostOutputLogic.
      CODI_INLINE void handleLowLevelFunction(codi::LowLevelFunctionEntry<Tape, Real, Identifier> const& func,
                                              codi::ByteDataView& llfData) {
        Impl& impl = cast();

        func.template call<codi::LowLevelFunctionEntryCallKind::IterateInputs>(
            &tape, llfData, reinterpret_cast<void (*)(Identifier*, void*)>(applyToInput_func), this);
        impl.applyPostInputLogic();

        llfData.reset();
        func.template call<codi::LowLevelFunctionEntryCallKind::IterateOutputs>(
            &tape, llfData, reinterpret_cast<void (*)(Identifier*, void*)>(applyToOutput_func), this);
        impl.applyPostOutputLogic();
      }

    private:

      CODI_INLINE Impl& cast() {
        return static_cast<Impl&>(*this);
      }
  };
}
