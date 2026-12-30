export type mmDistanceFunctionType = (seq1: string, seq2: string) => number;
export type mmDistanceFunctionArgs = {
    scoringMatrix: number[][];
    alphabetIndexes: {[id:string]:number};
    threshold?: number;
    maxLength?: number;
    /** The character the encoder gave the gap of an aligned column, if it encodes gaps: a position both sequences
     * are empty at is left out of the distance and of the length, a gap against a monomer is a full difference */
    gapChar?: string;
};
