/* eslint-disable max-len */

import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';
import * as rxjs from 'rxjs';
import {ClaudeRuntimeClient, PromptMode} from '../../claude/runtime-client';
import {UsageLimiter} from '../usage-limiter';
import {AIPanel} from '../panel';
import {runPromptWithLifecycle, RENDERED_EVENT} from '../ui';
import {AiFeature} from '../../claude/ai-feature';
import {SearchProvider} from '../prompt-suggestions';

interface AISearchFuncInfo {
  func: DG.Func;
  friendlyName: string;
  inputName: string;
  order: number;
}

/**
 * The idea is to provide single AI search provider which will decide which LLM to use based on user prompt.
 * This class will not care about individual LLM implementations, nor the presence of api keys and other needed things.
 */
const SEARCH_FEATURES: {[func: string]: AiFeature} = {Help: AiFeature.Help, Execute: AiFeature.Execute};

export class CombinedAISearchAssistant {
  private collectFunctions(): {[name: string]: AISearchFuncInfo} {
    // these function should have descriptions, one input of a string prompt and an output of a widget. meta.useWhen must be defined as well
    const functions = DG.Func.find({meta: {role: 'aiSearchProvider'}}).filter((f) => f.inputs.length >= 1 && f.inputs[0].type === 'string' &&
        f.description && f.outputs.length === 1 && (f.outputs[0].type as string) === 'widget' && f.options.useWhen);

    const functionMap: {[name: string]: AISearchFuncInfo} = {};
    for (const f of functions) {
      functionMap[f.name] = {
        func: f,
        friendlyName: f.friendlyName ?? f.name,
        inputName: f.inputs[0].name,
        order: Number.parseInt(f.options.order ?? '0') ?? 0,
      };
    }
    return functionMap;
  }

  private functions: {[name: string]: AISearchFuncInfo};
  private constructor() {
    this.functions = this.collectFunctions();
  }
  private static _instance: CombinedAISearchAssistant | null = null;
  public static get instance(): CombinedAISearchAssistant {
    if (this._instance === null)
      this._instance = new CombinedAISearchAssistant();
    return this._instance;
  }

  public async getResultWidget(prompt: string, provider?: SearchProvider): Promise<DG.Widget | null> {
    // a provider is the tab's friendly name; the order holds function names, as the ranking returns
    const direct = provider ? Object.values(this.functions).find((f) => f.friendlyName === provider)?.func.name : undefined;
    const functionOrder = direct ? [direct] : await this.getRelevantFunctionOrder(prompt);
    console.log(`Function order for execution: ${functionOrder.join(', ')}`);
    const remainingFunctions = Object.keys(this.functions).filter((fn) => !functionOrder.includes(fn));
    let moreBtn: HTMLButtonElement | null = null;
    // create a lazy tabcontrol with all functions, but the chosen one first
    const tabcontrol = ui.tabControl();

    const addFunctionTab = (functionName: string, setAsCurrentPane: boolean = false) => {
      const funcInfo = this.functions[functionName];
      let cachedHost: HTMLElement | null = null;
      const pane = tabcontrol.addPane(funcInfo.friendlyName, () => {
        if (!cachedHost)
          cachedHost = this.buildFunctionTabContent(funcInfo, prompt);
        return cachedHost;
      });
      if (setAsCurrentPane) tabcontrol.currentPane = pane;
      ui.tooltip.bind(pane.header, funcInfo.func.description);
    };

    const handleBtnClick = () => {
      const menu = ui.popupMenu();
      for (const functionName of remainingFunctions) {
        const funcFn = this.functions[functionName].friendlyName;
        menu.item(funcFn, () => {
          // Remove selected function from remaining list
          const index = remainingFunctions.indexOf(functionName);
          if (index !== -1) remainingFunctions.splice(index, 1);

          if (moreBtn && tabcontrol.header.contains(moreBtn))
            tabcontrol.header.removeChild(moreBtn);

          addFunctionTab(functionName, true);

          if (moreBtn && remainingFunctions.length > 0)
            tabcontrol.header.appendChild(moreBtn);
        });
      }
      menu.show();
    };

    for (const functionName of functionOrder)
      addFunctionTab(functionName);

    if (remainingFunctions.length) {
      moreBtn = ui.button('...', () => handleBtnClick(), 'Click to see other options');
      tabcontrol.header.appendChild(moreBtn);
    }

    tabcontrol.root.style.width = '100%';
    tabcontrol.root.style.height = 'unset';
    tabcontrol.root.style.minHeight = '300px';
    // d4 TabControl auto-hides the header stripe when only one pane is added; force it visible so tabs always show
    tabcontrol.header.style.display = 'flex';
    return DG.Widget.fromRoot(tabcontrol.root);
  }

  private buildFunctionTabContent(funcInfo: AISearchFuncInfo, prompt: string): HTMLElement {
    const host = ui.divV([], 'grokky-ai-search-tab-host');
    const chat = new AIPanel(`search-${funcInfo.func.name}`, grok.shell.v, {inline: true, feature: SEARCH_FEATURES[funcInfo.friendlyName]});
    chat.onRunRequest.subscribe((a) => runPromptWithLifecycle(chat, a.currentPrompt.prompt, grok.shell.v, 'search', undefined, a.currentPrompt.isAnswer));

    host.appendChild(ui.wait(async () => {
      const client = ClaudeRuntimeClient.getInstance();
      const firstStreamingEvent = new Promise<void>((resolve) => {
        const sub = rxjs.merge(client.onChunk, client.onToolActivity).subscribe((evt) => {
          if (evt.sessionId !== chat.sessionId)
            return;
          sub.unsubscribe();
          resolve();
        });
      });
      const rendered = new Promise<void>((resolve) => {
        const sub = grok.events.onCustomEvent(RENDERED_EVENT).subscribe((s) => {
          if (s !== chat.sessionId)
            return;
          sub.unsubscribe();
          resolve();
        });
      });

      const inputParam: {[key: string]: any} = {[funcInfo.inputName]: prompt};
      if (funcInfo.func.inputs.some((i) => i.name === 'sessionId'))
        inputParam['sessionId'] = chat.sessionId;
      const widget = await funcInfo.func.apply(inputParam) as DG.Widget | null;

      const mount = ui.div();
      if (widget == null) {
        chat.mountInto(mount);
        chat.appendArtifact(ui.divText('No result generated.'));
        return mount;
      }

      await Promise.race([firstStreamingEvent, rendered]);
      chat.mountInto(mount);
      widget.root.style.width = '100%';
      chat.appendArtifact(widget.root);
      return mount;
    }));

    return host;
  }

  private lastUiprompt: string = '';
  public resetSearchUI() {
    this.lastUiprompt = '';
  }

  public async searchUI(prompt: string, provider?: SearchProvider) {
    if (this.lastUiprompt === prompt)
      return;
    this.lastUiprompt = prompt;
    if (!await UsageLimiter.getInstance().tryCheckAndIncrement('search', 'Fast'))
      return;
    // add components to right places in ui
    const searchResultHost = document.getElementsByClassName('power-pack-search-host')[0];
    if (!searchResultHost) {
      console.warn('No search result host found for combined AI search.');
      return;
    }
    const spinner = ui.icons.spinner();
    spinner.style.color = 'var(--blue-1)';
    const searchingText = ui.divText('Grokking your question...', {style: {marginLeft: '8px'}});
    const loader = ui.divH([spinner, searchingText], {style: {alignItems: 'center', marginTop: '8px'}});
    const widgetDiv = ui.divV([loader], {style: {marginTop: '8px', marginBottom: '8px', alignItems: 'center', justifyContent: 'center', height: '100px'}});
    searchResultHost.prepend(widgetDiv);
    try {
      const widgetResult = await this.getResultWidget(prompt, provider);
      if (!widgetResult)
        throw new Error('No result widget generated.');
      loader.remove();
      widgetDiv.style.removeProperty('align-items');
      widgetDiv.style.removeProperty('justify-content');
      widgetDiv.style.removeProperty('height');
      widgetDiv.appendChild(widgetResult.root);
    } catch (error: any) {
      console.error('Error during Combined AI search:', error);
      widgetDiv.appendChild(ui.divText(`Error during Combined AI search: ${error.message}`));
    } finally {
      loader.remove();
    }
  }

  private async getRelevantFunctionOrder(prompt: string) {
    const functionNames = Object.keys(this.functions);
    const fullPrompt = `You are an intelligent assistant that helps to choose the best AI tool for a user's search query.
Given the following available functions and their descriptions along with descriptions of when to use them, rank only relevant functions in correct order (first being the best choice).
Leave out the functions only if they are super irrelevant, otherwise include them but make sure the best function is first in the list.
Available functions:
${Object.values(this.functions).map((f) => `Function name: ${f.func.name}
Description: ${f.func.description}
Use when: ${f.func.options.useWhen}`).join('\n\n')}

User query: ${prompt}`;

    const orderSchema = {
      type: 'object',
      properties: {
        order: {
          type: 'array',
          items: {type: 'string', enum: functionNames},
          description: 'Function names ranked by relevance, best first. Omit only clearly irrelevant functions.',
        },
      },
      required: ['order'],
      additionalProperties: false,
    } as const;

    let order = functionNames;
    try {
      const res = await ClaudeRuntimeClient.getInstance().query(fullPrompt, {
        systemPromptMode: PromptMode.None,
        outputSchema: orderSchema,
        feature: AiFeature.Search,
        logPrompt: prompt,
      });
      const parsed = (res as {order?: unknown})?.order;
      if (Array.isArray(parsed) && parsed.every((s) => typeof s === 'string' && this.functions[s]) && parsed.length > 0)
        order = parsed as string[];
      else
        console.error('Invalid function order response:', res);
    } catch (error) {
      console.error('Error getting function order from Claude:', error);
    }
    return order;
  }
}
