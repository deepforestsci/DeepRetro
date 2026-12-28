import { QueryClient, QueryClientProvider } from "@tanstack/react-query";
import { act, renderHook } from "@testing-library/react";
import { expect, test } from "vitest";

import { useViewerStore } from "./store";
import { useViewerActions } from "./useViewerActions";

test("upload and JSON edits select an existing step", () => {
  const client = new QueryClient();
  const { result } = renderHook(useViewerActions, {
    wrapper: ({ children }) => (
      <QueryClientProvider client={client}>{children}</QueryClientProvider>
    ),
  });
  const data = { steps: [{ step: 1, products: [{ smiles: "CCO" }] }] };
  act(() => {
    result.current.loadUploadedResult("route.json", data);
  });
  expect(useViewerStore.getState().selectedStepId).toBe("1");

  act(() => {
    result.current.applyRawJsonEdit("file:route.json", {
      steps: [{ step: 7, products: [{ smiles: "CO" }] }],
    });
  });
  expect(useViewerStore.getState().selectedStepId).toBe("7");
});
