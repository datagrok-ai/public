import {category, expect, expectObject, test} from '@datagrok-libraries/test/src/test';
import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {_package} from '../package-test';
// import * as ui from 'datagrok-api/ui';
// import * as DG from 'datagrok-api/dg';

category('UserSettingsStorage', () => {
  test('Add and get value', async () => {
    const storageName = 'js-api-storage-name1';
    const key = 'postValueKey';
    const value = 'value';
    grok.userSettings.add(storageName, key, value);
    expect(grok.userSettings.getValue(storageName, key), value);
  });

  test('AddAll and get map', async () => {
    const storageName = 'js-api-storage-name2';
    const value = {'key': 'value'};
    grok.userSettings.addAll(storageName, value);
    const receivedValue = grok.userSettings.get(storageName);
    expect(JSON.stringify(receivedValue), JSON.stringify(value));
  });

  test('put', async () => {
    const storageName = 'js-api-storage-name3';
    const value1 = {'key1': 'value1'};
    const value2 = {'key2': 'value2'};

    grok.userSettings.addAll(storageName, value1);
    grok.userSettings.addAll(storageName, value2);
    expectObject(grok.userSettings.get(storageName) ?? {}, {'key1': 'value1', 'key2': 'value2'});
    grok.userSettings.put(storageName, value2);
    expectObject(grok.userSettings.get(storageName) ?? {}, value2);
  });

  test('delete', async () => {
    const storageName = 'js-api-storage-name4';
    const key = 'postValueKey';
    const value = 'value';

    grok.userSettings.add(storageName, key, value);
    grok.userSettings.delete(storageName, key);

    const receivedValue = grok.userSettings.getValue(storageName, key);
    expect(receivedValue == undefined);
  }, {stressTest: true});

  test('flush', async () => {
    const storageName = 'js-api-storage-name5';
    const key = 'flushKey';
    const value = `value-${Date.now()}`;
    try {
      grok.userSettings.add(storageName, key, value);
      await grok.userSettings.flush();
      expect(await grok.dapi.userDataStorage.getValue(storageName, key), value);
    } finally {
      grok.userSettings.delete(storageName, key);
      await grok.userSettings.flush();
      await grok.dapi.userDataStorage.remove(storageName, key);
    }
  });

  test('a save keeps the keys another tab saved', async () => {
    const name = `js-api-storage-tabs-${DG.Utils.randomString(6)}`;
    try {
      grok.userSettings.addAll(name, {'a %': '1', 'b': '1'});
      await grok.userSettings.flush();
      await grok.dapi.userDataStorage.postValue(name, 'other', '1');
      await grok.dapi.userDataStorage.postValue(name, 'b', 'newer');
      grok.userSettings.addAll(name, {...grok.userSettings.get(name), 'c Ω': '1'});
      grok.userSettings.delete(name, 'a %');
      await grok.userSettings.flush();
      expectObject(await grok.dapi.userDataStorage.get(name), {'b': 'newer', 'c Ω': '1', 'other': '1'});
      expect('a %' in await grok.dapi.userDataStorage.get(name), false);
      grok.userSettings.put(name, {'only': '1'});
      await grok.userSettings.flush();
      expect(Object.keys(await grok.dapi.userDataStorage.get(name)).join(), 'only');
    } finally {
      grok.userSettings.delete(name, null as any);
      await grok.userSettings.flush();
    }
  });

  test('credentials', async () => {
    try {
      const url = `${grok.dapi.root}/credentials/for/${_package.name}`;
      const headers = new Headers();
      headers.append('Content-Type', 'application/json');

      const requestOptions: RequestInit = {
        method: 'POST',
        headers: headers,
        credentials: 'include',
        body: JSON.stringify({test: 'test'}),
      };
      await fetch(url, requestOptions);
      const credentialsParams = (await _package.getCredentials()).parameters;

      expect(credentialsParams['test'], 'test');
    } finally {
      const cred = await _package.getCredentials();
      if (cred) {
        try {
          cred.parameters.delete('test');
          if (cred.parameters.size() > 1)
            await grok.dapi.credentials.save(cred);
          else
            await grok.dapi.credentials.delete(cred);
        } catch (_) {}
      }
    }
  });

}, {owner: 'oserhiienko@datagrok.ai'});
