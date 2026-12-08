# **************************************************************************
# *
# * Authors:     Carlos Oscar Sorzano (coss@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

from pwem.protocols import EMProtocol
from pyworkflow.protocol import params

from pwchem.utils import fillEmptyAttributes

UNIQUE, UNION, INTERSECTION, DIFFERENCE, FILTER, REMCOl, RANK, BEST = list(range(8))

class ProtChemOperateSet(EMProtocol):
    """
    AI Generated:

    Protocol to perform operations over generic EMSet objects.

    This protocol provides a flexible framework to manipulate sets by applying
    classical set operations as well as attribute-based filtering, ranking,
    and column manipulation.

    Supported operations
    --------------------
    Set operations:
        - Unique:
            Removes duplicated elements based on a reference column.
        - Union:
            Combines multiple sets into one.
        - Intersection:
            Keeps only elements present in all input sets.
        - Difference:
            Removes elements from the main set that are present in a second set.

    Modification operations:
        - Filter:
            Keeps elements that satisfy a condition on a given attribute.
        - Remove columns:
            Removes specified attributes from each element.
        - Ranking:
            Selects top/bottom elements based on a numeric attribute.
        - Best:
            Selects the best element (min/max) per unique reference value.

    Inputs
    ------
    operation:
        Operation to perform. Options include:
        Unique, Union, Intersection, Difference, Filter,
        Remove columns, Ranking, Best.

    removeDuplicates:
        If enabled, duplicated elements (based on reference column)
        will be removed.

    refColumn:
        Attribute used as identifier for set operations and duplicate handling.
        If empty, '_objId' is used by default.

    filterColumn:
        Attribute used for filtering, ranking, or selecting best elements.

    filterOp:
        Operation used in filtering:
        - Numeric: ==, >, >=, <, <=, !=
        - Range: between
        - String: startswith, endswith, contains
        - Negative string: does not startwith, does not end with, does not contain

    filterValue:
        Reference value used in filtering or ranking.

    filterValue2:
        Secondary value used for "between" filtering.

    smallerIsBetter:
        Defines ranking direction for "Best" operation.
        - True: smaller values are preferred
        - False: larger values are preferred

    remColumns:
        List of attributes to remove (semicolon-separated).

    threshold:
        Used in ranking:
        - Integer: number of elements to keep
        - Float (0-1): proportion of dataset
        - Percentage (e.g., "10%")
        - Negative values: select lowest values instead of highest

    inputSet:
        Primary input set (used in most operations).

    inputMultiSet:
        Multiple input sets (used for Union, Intersection, Best).

    secondSet:
        Secondary set used in Difference operation.

    Workflow
    --------
    1. Operation selection
       - Determines which logic branch is executed.

    2. Element processing
       - Iterates through input sets
       - Extracts reference attribute values
       - Applies operation-specific logic:
         * grouping (Union/Intersection)
         * filtering (Filter)
         * comparison (Best/Ranking)

    3. Attribute evaluation
       - Numeric comparisons via operators
       - String operations (startswith, contains, etc.)
       - Range filtering (between)

    4. Output construction
       - Creates a new set based on input type
       - Clones selected elements
       - Optionally reassigns object IDs (Union/Intersection/Best)

    Output
    ------
    outputSet:
        A new EMSet containing the processed elements.

    Behavior details
    ----------------
    - Duplicate handling:
        Controlled via `removeDuplicates` and reference column.

    - Attribute handling:
        Attributes are accessed dynamically using getAttributeValue.

    - Cloning:
        Items are cloned before insertion to avoid modifying originals.

    - ID reassignment:
        In some operations (Union, Intersection, Best),
        object IDs are reassigned sequentially.

    Validation
    ----------
    - Ensures required attributes exist in input elements.
    - Converts filter values to correct data types (int/float) when needed.
    - Handles missing or None values in comparisons.

    Notes
    -----
    - Filtering relies on Python evaluation (`eval`) for numeric operators.
    - Ranking supports flexible threshold definitions (absolute, relative, percentage).
    - Best operation groups elements by reference column and selects optimal values.
    - Designed to work with any EMSet-compatible object in Scipion.

    Summary
    -------
    This protocol is a general-purpose tool for:
    - Set algebra operations
    - Attribute-based filtering
    - Data reduction and ranking
    - Dataset restructuring

    It enables flexible and reusable manipulation of structured datasets
    within Scipion workflows.
    """
    _label = 'operate set'

    def _defineParams(self, form):
        form.addSection(label='Input')
        group = form.addGroup('Operation')
        group.addParam('operation', params.EnumParam, label='Operation: ', default=0,
                      choices=['Unique', 'Union', 'Intersection', 'Difference', 'Filter', 'Remove columns',  'Ranking', 'Best'],
                      help='-Sets operations: Duplicates share the same reference column value\n'
                           '\tUnique: keep just one item with the same reference column value. Similar to remove '
                           'duplicates.\n\tUnion: merges two or more sets.\n\tIntersection: keep only the items '
                           'repeated in all the input sets.\n\tDifference: keep only the items in the first set that '
                           'are not present in the second.\n\n-Modification operations:\n\tFilter: outputs only '
                           'those items passing the filter\n\tRemove columns: remove the specified columns\n\t'
                           'Ranking: outputs only the top/bottom elements for the specified column.\n\t'
                           'Best: return the best element (defined as the one with the higher/lower values of the '
                           'filter column) for each unique element of the reference column.')

        group.addParam('removeDuplicates', params.BooleanParam, default=False,
                       label='Remove duplicates: ', condition='not operation in [0, 7]',
                       help='Remove elements with the reference column value repeated')
        group.addParam('refColumn', params.StringParam, label='Reference column: ', default='',
                       condition='removeDuplicates or operation in [0, 1, 2, 3, 7]',
                       help='Reference attribute for the set operation.')

        group.addParam('filterColumn', params.StringParam, label='Filter column: ',
                       condition='(operation in [4, 6, 7])',
                       help='Attribute for the set filtering.')
        group.addParam('filterOp', params.EnumParam, label='Filter operation: ',
                      condition='(operation==4)', default=0,
                      choices=['==', '>', '>=', '<', '<=', '!=', 'between', 'startswith', 'endswith', 'contains', 
                               'does not startwith', 'does not end with', 'does not contain'])
        group.addParam('filterValue', params.StringParam,
                       label='Value: ', condition='(operation==4)',
                       help='Value to use in the filter')
        group.addParam('filterValue2', params.StringParam,
                       label='Lower Value: ', condition='(operation==4 and filterOp==6)',
                       help='Value to use in the filter')
        group.addParam('smallerIsBetter', params.BooleanParam, label="Smaller is better?: ",
                       default=True, condition='operation==7',
                       help='Define the direction of the score, whether small values are prefered')
        
        group.addParam('remColumns', params.StringParam, label='Remove columns: ', condition='operation==5',
                       help='They must exist in the input database list. Separated by semicolons '
                            '(e.g. column1 ; column2 ; ...)')
        group.addParam('threshold', params.StringParam, label="Threshold: ", condition="operation==6",
                      help='Number/proportion of items to keep:\n\tNumber: n>=1 \n\tProportion: 0<n<1\n\tPercentage: n%\n\n'
                           'Higher/lower values of the attribute: \n\tHigher: positive number\n\tLower: negative number\n\n'
                           'e.g: "-10%" == "-0.1" == 10% of the items with lower values\n'
                           'e.g: "5" == 5 items with higher values')

        group = form.addGroup('Input')
        group.addParam('inputSet', params.PointerParam, pointerClass="EMSet", label='Set to filter: ',
                       condition='not operation in [1, 2, 7]', help='Principal set to operate')
        group.addParam('inputMultiSet', params.MultiPointerParam, pointerClass="EMSet", allowsNull=True,
                      label='Input sets: ', condition='operation in [1, 2, 7]')
        group.addParam('secondSet', params.PointerParam, pointerClass="EMSet", condition="operation==3",
                      label='Set with items to remove: ',
                      help='Secondary set to operate')

    # --------------------------- INFO functions ----------------------------
    def _validate(self):
        errors = []
        if self.operation.get() in [UNION, INTERSECTION, BEST]:
            if not len(self.inputMultiSet):
                errors.append('*Input sets* cannot be EMPTY.')
            elif any(pointer.get() is None for pointer in self.inputMultiSet):
                errors.append('*Input sets* cannot have EMPTY items, a set is not available yet.')
        return errors

    # --------------------------- INSERT steps functions --------------------
    def _insertAllSteps(self):
        self._insertFunctionStep('operateStep')

    def operateStep(self):
        outputDict, tmpDict = {}, {}
        opAttr = self.refColumn.get() if self.refColumn.get() else '_objId'
        
        if self.operation.get() == UNIQUE:
            for item in self.inputSet.get():
                opId = self.getAttrValue(item, opAttr)
                self.addItem(outputDict, opId, item, allowDup=False)
                
        elif self.operation.get() == UNION:
            inputSets = fillEmptyAttributes(self.inputMultiSet)
            for inSet in inputSets:
                for item in inSet.get():
                    opId = self.getAttrValue(item, opAttr)
                    self.addItem(outputDict, opId, item)
                  
        elif self.operation.get() == INTERSECTION:
            idsLists = []
            inputSets = fillEmptyAttributes(self.inputMultiSet)
            for inSet in inputSets:
                curList = []
                for item in inSet.get():
                    opId = self.getAttrValue(item, opAttr)
                    tmpDict[opId] = [] if not opId in tmpDict else tmpDict[opId] + [item.clone()]
                    curList.append(opId)
                idsLists.append(curList)

            interIds = set(idsLists[0])
            for idList in idsLists[1:]:
                interIds = interIds.intersection(set(idList))

            for interId in interIds:
                for item in tmpDict[interId]:
                    self.addItem(outputDict, interId, item)

        elif self.operation.get() == DIFFERENCE:
            removeIds = []
            for item in self.secondSet.get():
                opId = self.getAttrValue(item, opAttr)
                removeIds.append(opId)

            for item in self.inputSet.get():
                opId = self.getAttrValue(item, opAttr)
                if not opId in removeIds:
                    self.addItem(outputDict, opId, item)
        
        elif self.operation.get()==FILTER:
            filterOp = self.filterOp.get()
            referenceValue = self.getRefValue()
            
            if filterOp == 6:
                referenceValue2 = self.getRefValue(2)

            for item in self.inputSet.get():
                opId = self.getAttrValue(item, opAttr)
                value = item.getAttributeValue(self.filterColumn.get())
                if value is None:
                    # An empty value matches no condition, so the item is not kept
                    continue

                add = False
                if filterOp in [0, 1, 2, 3, 4, 5]: # ==, >, ...
                    add = eval('{}{}{}'.format(value, self.getEnumText('filterOp'), referenceValue))

                elif filterOp == 6:  # between
                    add = (value <= referenceValue and value >= referenceValue2)
                elif filterOp == 7:  #startswith
                    add = value.startswith(referenceValue)
                elif filterOp == 8:  # endswith
                    add = value.endswith(referenceValue)
                elif filterOp == 9:  # contains
                    add = referenceValue in value
                elif filterOp == 10:  # does not startswith
                    add = not (value.startswith(referenceValue))
                elif filterOp == 11:  # does not endswith
                    add = not (value.endswith(referenceValue))
                elif filterOp == 12:  # does not contains
                    add = not (referenceValue in value)

                if add:
                    self.addItem(outputDict, opId, item)

        elif self.operation.get()==REMCOl:
            remList=[x.strip() for x in self.remColumns.get().split(';')]

            ignoreList=[]
            for name, _ in self.inputSet.get().getFirstItem().getAttributes():
                if name in remList:
                    ignoreList.append(name)

            for item in self.inputSet.get():
                newEntry = self.inputSet.get().ITEM_TYPE()
                newEntry.copy(item, ignoreAttrs=ignoreList)

                opId = self.getAttrValue(newEntry, opAttr)
                self.addItem(outputDict, opId, newEntry)

        elif self.operation.get() == RANK:
            outNumber, descending = self.parseTopRankParam()

            # Items with an empty value are never selected
            V = []
            for entry in self.inputSet.get():
                value = entry.getAttributeValue(self.filterColumn.get())
                if value is not None:
                    V.append(value)
            V.sort(reverse=descending)

            threshold = V[outNumber] if outNumber < len(V) else None

            for item in self.inputSet.get():
                opId = self.getAttrValue(item, opAttr)
                value = item.getAttributeValue(self.filterColumn.get())
                if value is None:
                    continue
                if threshold is None:
                    # Fewer ranked items than asked for: every one of them is selected
                    self.addItem(outputDict, opId, item)
                elif descending and value>threshold:
                    self.addItem(outputDict, opId, item)
                elif not descending and value<threshold:
                    self.addItem(outputDict, opId, item)

        elif self.operation.get() == BEST:

            inputSets = fillEmptyAttributes(self.inputMultiSet)
            for inSet in inputSets:
                for item in inSet.get():
                    opId = self.getAttrValue(item, opAttr)
                    value = item.getAttributeValue(self.filterColumn.get())
                    if value is None:
                        continue

                    isBetter = False
                    if opId not in outputDict:
                        isBetter = True
                    else:
                        prevValue = outputDict[opId][0].getAttributeValue(self.filterColumn.get())
                        if (self.smallerIsBetter.get() and value < prevValue) or \
                                (not self.smallerIsBetter.get() and value > prevValue):
                            isBetter = True

                    if isBetter:
                        outputDict[opId] = [item.clone()]


        if len(outputDict)>0:
            outputSet = self.getRepInputSet().get().createCopy(self._getPath(), copyInfo=True)
            i = 1
            for itemId, itemList in outputDict.items():
                for item in itemList:
                    if self.operation.get() in [UNION, INTERSECTION, BEST]:
                        item.setObjId(i)
                        i += 1
                    outputSet.append(item)

            outputArgs = {self.getRepInputSet().getExtended(): outputSet}
            self._defineOutputs(**outputArgs)


    ######################## UTILS functions #################

    def getRepInputSet(self):
        if self.operation.get() in [1, 2, 7]:
            return self.inputMultiSet[0]
        else:
            return self.inputSet

    def addItem(self, dic, itemId, item, allowDup=None):
        allowDup = not self.removeDuplicates.get() if allowDup is None else allowDup

        if itemId in dic and allowDup:
            dic[itemId] += [item.clone()]
        else:
            dic[itemId] = [item.clone()]
        return dic

    def getRefValue(self, idx=1):
        referenceValue = self.filterValue.get() if idx == 1 else self.filterValue2.get()
        value = None
        for item in self.inputSet.get():
            value = item.getAttributeValue(self.filterColumn.get())
            if value is not None:
                break

        if isinstance(value, float):
            referenceValue = float(referenceValue)
        elif isinstance(value, int):
            referenceValue = int(referenceValue)
        return referenceValue

    def parseTopRankParam(self):
        descending = True
        inputSet, threshold = self.inputSet.get(), self.threshold.get().strip()
        # Filed with % at the end
        if threshold.endswith('%'):
            perc = float(threshold[:-1])
            finalNumber = round(perc * len(inputSet) / 100)

        # percentage specified in decimal format.
        elif -1 < float(threshold) < 1:
            prop = float(threshold)
            finalNumber = round(prop * len(inputSet))

        # Else integers (positive or negative).
        else:
            finalNumber = int(float(threshold))

        # If negative
        if finalNumber < 0:
            finalNumber = abs(finalNumber)
            descending = False

        return finalNumber, descending

    def getAttrValue(self, item, opAttr):
        try:
            opId = getattr(item, opAttr).get()
        except:
            opId = getattr(item, opAttr)
        return opId
