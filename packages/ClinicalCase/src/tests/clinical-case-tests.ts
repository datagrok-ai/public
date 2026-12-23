import { category, test } from "@datagrok-libraries/test/src/test";
import { awaitCheck, expect } from "@datagrok-libraries/test/src/test";
import { QuestionnaiesView } from "../views/questionnaires-view";
import { ClinicalStudy } from "../clinical-study";
import { studies } from "../utils/app-utils";
import { CDISC_STANDARD } from "../utils/types";
import { createClinCaseTableView } from "../utils/views-creation-utils";
import { VALIDATION_VIEW_NAME } from "../constants/view-names-constants";
import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import { createValidationView } from "../views/validation-table-view";
import { first } from 'rxjs/operators';
import { readDataframe, _testBaselineEndpoint, _testCumulativeEnrollment, _testHysLaw, _testLabChangesBetweenMinMax, _testLabChangesComparedToBaseline, _testLabChangesRelatedToRef, _testLabValuesByVisit, _testOpenApp, _testPatientVisit, _testStudyVisit, _testSurvivalDataframe, _testValidation } from "./utils";

category('clinicalCase', () => {

    test('clinicalCase.appOpensWithountExceptions', async () => {
        await _testOpenApp();
    })

    test('clinicalCase.cumulativeEnrollment', async () => {
        await _testCumulativeEnrollment();
    })

    test('clinicalCase.validation', async () => {
        await _testValidation();
    })

    test('clinicalCase.hysLaw', async () => {
        await _testHysLaw();
    })

    test('clinicalCase.baselineEndpoint', async () => {
        await _testBaselineEndpoint();
    })

    test('clinicalCase.labValuesByVisit', async () => {
        await _testLabValuesByVisit();
    })

    test('clinicalCase.survivalDataframe', async () => {
        await _testSurvivalDataframe();
    })

    test('clinicalCase.labChangesComparedToBaseline', async () => {
        await _testLabChangesComparedToBaseline();
    })

    test('clinicalCase.labChangesBetweenMinMax', async () => {
        await _testLabChangesBetweenMinMax();
    })

    test('clinicalCase.labChangesRelatedToRef', async () => {
        await _testLabChangesRelatedToRef();
    })

    test('clinicalCase.studyVisit', async () => {
        await _testStudyVisit();
    })

    test('clinicalCase.patientVisit', async () => {
        await _testPatientVisit();
    })

    test('clinicalCase.questionnairesPanelWithoutSelectedQuestion', async () => {
        const view = new QuestionnaiesView('Questionnaires', 'test-study');
        const panel = await view.propertyPanel();
        expect(panel.textContent.includes('Select a question'), true);
    })

    test('clinicalCase.studyInitTwiceWhileValidating', async () => {
        const study = new ClinicalStudy({name: 'test-init-twice', standard: CDISC_STANDARD.SDTM});
        studies[study.studyId] = study;
        try {
            for (const domain of ['dm', 'sv', 'ae'])
                study.domains[domain] = await readDataframe(`${domain}.csv`);
            study.validate = () => new Promise<void>(() => {}); // validation still running
            study.init();
            study.init(); // the study node is expanded again before validation completes
            expect(study.domains.ae.columns.names().filter((it) => it === 'AESTDY_CALCULATED').length, 1);
        } finally {
            delete studies[study.studyId];
        }
    })

    test('clinicalCase.validationViewBeforeResults', async () => {
        const study = new ClinicalStudy({name: 'test-validation-view', standard: CDISC_STANDARD.SDTM});
        studies[study.studyId] = study;
        try {
            for (const domain of ['dm', 'sv', 'ae'])
                study.domains[domain] = await readDataframe(`${domain}.csv`);
            // validation still running
            let view = createClinCaseTableView(study.studyId, VALIDATION_VIEW_NAME).view;
            expect(view.type === DG.TYPE.TABLE_VIEW, false);
            expect(view.root.textContent.includes('Validation in progress'), true);
            // validation failed
            study.validationError = 'There is no _datasets.csv file';
            view = createClinCaseTableView(study.studyId, VALIDATION_VIEW_NAME).view;
            expect(view.root.textContent.includes('Validation failed: There is no _datasets.csv file'), true);
        } finally {
            delete studies[study.studyId];
        }
    })

    test('clinicalCase.failedValidationShownWithRetry', async () => {
        const study = new ClinicalStudy({name: 'test-failed-validation', standard: CDISC_STANDARD.SDTM});
        studies[study.studyId] = study;
        const studyFolder = `System:AppData/ClinicalCase/SDTM/${study.studyId}`;
        const resultsPath = `${studyFolder}/validation_results.json`;
        try {
            await grok.dapi.files.writeAsText(resultsPath, 'not a validation result');
            await study.validate();
            expect(study.validationError != null, true);
            // the corrupt cache is removed, so that a retry validates again instead of failing the same way
            expect(await grok.dapi.files.exists(resultsPath), false);
            const placeholder: HTMLElement = createValidationView(study.studyId).placeholder;
            expect(placeholder.textContent.includes('Validation failed'), true);

            await grok.dapi.files.writeAsText(resultsPath, '{}'); // stands in for the fresh validation results
            const completed = study.validationCompleted.pipe(first()).toPromise();
            placeholder.querySelector('button').click();
            expect(await completed, true);
            await awaitCheck(() => placeholder.textContent.includes('Validation completed'), 'Retry did not complete', 5000);
        } finally {
            delete studies[study.studyId];
            if (await grok.dapi.files.exists(resultsPath))
                await grok.dapi.files.delete(resultsPath);
            await grok.dapi.files.delete(studyFolder); // the app lists every SDTM folder as a study
        }
    })

});