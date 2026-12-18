// this file was generated automatically from grok_shared classes declarations


export interface IUserReport {
  sendEmail: boolean;

  createdOn: any;

  type: string;

  jiraTicket: string;

  isAuto: boolean;

  isResolved: boolean;

  number: number;

  description: string;

  reporter: any;

  assignee: any;

  errorMessage: string;

  errorStackTrace: string;

  errorStackTraceHash: string;

  labels: Array<string>;

  options: {[index: string]: any};

  data: any;

  friendlyName: string;

  name: string;

  id: string;

  securityObject: any;

  projectRelations: Array<any>;

  /** True is this object was deleted. */
  isDeleted: boolean;

  bindId: string;

  bid: string;

  namespace: string;

  isOnServer: boolean;

  isDirty: boolean;

}

